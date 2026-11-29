//! SIMD `memchr` `.fai` parser and builder matching `samtools faidx` byte-for-byte.

use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

use kairyu_mem_budget::detect_defaults;
use memchr::memchr;
use memmap2::Mmap;

use crate::bgzf::{build_bgzf_indices, is_gzip_magic};
use crate::FaidxError;

/// Single `.fai` index entry plus derived byte-end boundaries.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaiRecord {
    pub name: String,
    pub rlen: u64,
    pub offset: u64,
    pub lenc: u64,
    pub lenb: u64,
    pub bend: u64,
    pub prev_bend: u64,
}

impl FaiRecord {
    #[inline]
    pub fn compute_bend(rlen: u64, offset: u64, lenc: u64, lenb: u64) -> u64 {
        if lenc == 0 {
            offset
        } else {
            let nlines = rlen.div_ceil(lenc);
            let nl = lenb.saturating_sub(lenc);
            offset + nlines * nl + rlen
        }
    }

    pub fn new(
        name: String,
        rlen: u64,
        offset: u64,
        lenc: u64,
        lenb: u64,
        prev_bend: u64,
    ) -> Self {
        let bend = Self::compute_bend(rlen, offset, lenc, lenb);
        Self {
            name,
            rlen,
            offset,
            lenc,
            lenb,
            bend,
            prev_bend,
        }
    }
}

#[inline]
fn check_bad_lines(bad_lines: &[(u64, u64)], last_line: u64) -> bool {
    match bad_lines.len() {
        0 => true,
        1 => bad_lines[0].0 == last_line,
        2 => {
            if bad_lines[0].0 == last_line {
                false
            } else {
                bad_lines[1].0 == last_line
                    && bad_lines[1].1 == 1
                    && bad_lines[0].0 + 1 == last_line
                    && bad_lines[0].1 > 1
            }
        }
        _ => false,
    }
}

/// Streaming SIMD line scanner building `.fai` records from either an `mmap` slice
/// or sequential decompressed BGZF blocks.
pub struct FaiScanner {
    filename: String,
    records: Vec<FaiRecord>,
    rname: Option<String>,
    offset: u64,
    thisoffset: u64,
    rlen: u64,
    clen: u64,
    blen: u64,
    line_idx: u64,
    prev_bend: u64,
    valid_entry: bool,
    has_any_line: bool,
    bad_lines: Vec<(u64, u64)>,
    pending: Vec<u8>,
}

impl FaiScanner {
    pub fn new(filename: impl Into<String>) -> Self {
        Self {
            filename: filename.into(),
            records: Vec::new(),
            rname: None,
            offset: 0,
            thisoffset: 0,
            rlen: 0,
            clen: 0,
            blen: 0,
            line_idx: 0,
            prev_bend: 0,
            valid_entry: false,
            has_any_line: false,
            bad_lines: Vec::with_capacity(4),
            pending: Vec::new(),
        }
    }

    /// Feed a contiguous slice of raw FASTA bytes (plain mmap or inflated BGZF block).
    pub fn feed_slice(&mut self, data: &[u8]) -> Result<(), FaidxError> {
        if data.is_empty() {
            return Ok(());
        }
        let mut pos = 0usize;

        if !self.pending.is_empty() {
            if let Some(nl) = memchr(b'\n', data) {
                let mut line_buf = std::mem::take(&mut self.pending);
                line_buf.extend_from_slice(&data[..=nl]);
                self.process_line(&line_buf)?;
                pos = nl + 1;
            } else {
                self.pending.extend_from_slice(data);
                return Ok(());
            }
        }

        while pos < data.len() {
            let rest = &data[pos..];
            if let Some(nl) = memchr(b'\n', rest) {
                self.process_line(&rest[..=nl])?;
                pos += nl + 1;
            } else {
                self.pending.extend_from_slice(rest);
                break;
            }
        }
        Ok(())
    }

    #[inline]
    fn process_line(&mut self, line: &[u8]) -> Result<(), FaidxError> {
        self.has_any_line = true;
        let line_blen = line.len() as u64;

        let mut content_end = line.len();
        while content_end > 0 && (line[content_end - 1] == b'\n' || line[content_end - 1] == b'\r')
        {
            content_end -= 1;
        }
        let line_clen = content_end as u64;
        let first_byte = line[0];

        if self.rname.is_none() && first_byte != b'>' {
            if first_byte == b';' || line[..content_end].iter().all(|b| b.is_ascii_whitespace()) {
                self.offset += line_blen;
                self.line_idx += 1;
                return Ok(());
            }
            return Err(FaidxError::Indexing(format!(
                "unexpected text before first '>' header in {} at line {}",
                self.filename,
                self.line_idx + 1
            )));
        }

        if first_byte == b'>' {
            let prev_line = self.line_idx.saturating_sub(1);
            let valid = check_bad_lines(&self.bad_lines, prev_line);
            self.valid_entry = valid;
            if valid {
                if let Some(prev_name) = self.rname.take() {
                    let rec = FaiRecord::new(
                        prev_name,
                        self.rlen,
                        self.thisoffset,
                        self.clen,
                        self.blen,
                        self.prev_bend,
                    );
                    self.prev_bend = rec.bend;
                    self.records.push(rec);
                }
            } else {
                let prev_name = self.rname.as_deref().unwrap_or("");
                let bad_line_num = self.bad_lines[0].0 + 1;
                return Err(FaidxError::Indexing(format!(
                    "inconsistent FASTA line length in >{prev_name} at line {bad_line_num}"
                )));
            }

            self.blen = 0;
            self.rlen = 0;
            self.clen = 0;
            self.bad_lines.clear();

            let header_slice = &line[1..content_end];
            let parsed_name = match std::str::from_utf8(header_slice) {
                Ok(s) => s.split_whitespace().next().map(str::to_string),
                Err(_) => header_slice
                    .iter()
                    .position(|b| !b.is_ascii_whitespace())
                    .map(|start| {
                        let tail = &header_slice[start..];
                        let len = tail
                            .iter()
                            .position(|b| b.is_ascii_whitespace())
                            .unwrap_or(tail.len());
                        String::from_utf8_lossy(&tail[..len]).into_owned()
                    }),
            };

            match parsed_name {
                Some(name) if !name.is_empty() => {
                    self.rname = Some(name);
                }
                _ => {
                    let raw = String::from_utf8_lossy(&line[..content_end]);
                    return Err(FaidxError::Indexing(format!(
                        "empty or invalid sequence name '{raw}' at line {}",
                        self.line_idx + 1
                    )));
                }
            }

            self.offset += line_blen;
            self.thisoffset = self.offset;
            self.line_idx += 1;
        } else {
            if self.blen == 0 {
                self.blen = line_blen;
            }
            if self.clen == 0 {
                self.clen = line_clen;
            }
            if line_blen != self.blen || line_blen == 1 {
                self.bad_lines.push((self.line_idx, line_blen));
            }
            self.offset += line_blen;
            self.rlen += line_clen;
            self.line_idx += 1;
        }

        Ok(())
    }

    /// Finish scanning at EOF and return all `.fai` records.
    pub fn finish(mut self) -> Result<Vec<FaiRecord>, FaidxError> {
        if !self.pending.is_empty() {
            let tail = std::mem::take(&mut self.pending);
            self.process_line(&tail)?;
        }

        if !self.valid_entry {
            return Err(FaidxError::Indexing(format!(
                "FASTA file {} contains no valid '>' sequence header",
                self.filename
            )));
        }

        if self.has_any_line {
            let last_line = self.line_idx - 1;
            if check_bad_lines(&self.bad_lines, last_line) {
                if let Some(name) = self.rname.take() {
                    let rec = FaiRecord::new(
                        name,
                        self.rlen,
                        self.thisoffset,
                        self.clen,
                        self.blen,
                        self.prev_bend,
                    );
                    self.records.push(rec);
                }
            } else {
                let prev_name = self.rname.as_deref().unwrap_or("");
                let bad_line_num = self.bad_lines[0].0 + 1;
                return Err(FaidxError::Indexing(format!(
                    "inconsistent FASTA line length in >{prev_name} at line {bad_line_num}"
                )));
            }
        }

        Ok(self.records)
    }
}

/// Format `.fai` records into exact `samtools faidx` tab-separated text.
pub fn format_fai(records: &[FaiRecord]) -> String {
    let mut out = String::with_capacity(records.len() * 48);
    for r in records {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}",
            r.name, r.rlen, r.offset, r.lenc, r.lenb
        );
    }
    out
}

/// Parse `.fai` tab-separated text into `Vec<FaiRecord>`.
pub fn parse_fai_str(text: &str) -> Result<Vec<FaiRecord>, FaidxError> {
    let mut records = Vec::new();
    let mut prev_bend = 0u64;
    for raw_line in text.lines() {
        let line = raw_line.trim_end();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let name = parts
            .next()
            .ok_or_else(|| FaidxError::Indexing(format!("malformed .fai line: {line}")))?;
        let rlen: u64 = parts
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FaidxError::Indexing(format!("malformed .fai rlen: {line}")))?;
        let offset: u64 = parts
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FaidxError::Indexing(format!("malformed .fai offset: {line}")))?;
        let lenc: u64 = parts
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FaidxError::Indexing(format!("malformed .fai lenc: {line}")))?;
        let lenb: u64 = parts
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FaidxError::Indexing(format!("malformed .fai lenb: {line}")))?;
        let rec = FaiRecord::new(name.to_string(), rlen, offset, lenc, lenb, prev_bend);
        prev_bend = rec.bend;
        records.push(rec);
    }
    Ok(records)
}

/// Write `.fai` records to `index_path`.
pub fn write_fai(index_path: &Path, records: &[FaiRecord]) -> Result<(), FaidxError> {
    let text = format_fai(records);
    let file = File::create(index_path).map_err(|e| {
        FaidxError::Io(format!(
            "could not create .fai index {}: {e}",
            index_path.display()
        ))
    })?;
    let mut writer = BufWriter::new(file);
    writer.write_all(text.as_bytes()).map_err(|e| {
        FaidxError::Io(format!(
            "failed writing .fai index {}: {e}",
            index_path.display()
        ))
    })?;
    writer.flush().map_err(|e| {
        FaidxError::Io(format!(
            "failed flushing .fai index {}: {e}",
            index_path.display()
        ))
    })?;
    Ok(())
}

/// Read and parse an existing `.fai` file.
pub fn read_fai(index_path: &Path) -> Result<Vec<FaiRecord>, FaidxError> {
    let text = std::fs::read_to_string(index_path).map_err(|e| {
        FaidxError::Io(format!(
            "could not read .fai index {}: {e}",
            index_path.display()
        ))
    })?;
    parse_fai_str(&text)
}

/// Build `.fai` for a plain (uncompressed) FASTA file via `mmap` + SIMD `memchr`.
pub fn build_plain_fai(
    fasta_path: &Path,
    index_path: Option<&Path>,
) -> Result<Vec<FaiRecord>, FaidxError> {
    let file = File::open(fasta_path).map_err(|e| {
        FaidxError::Io(format!("cannot open FASTA {}: {e}", fasta_path.display()))
    })?;
    let meta = file
        .metadata()
        .map_err(|e| FaidxError::Io(e.to_string()))?;
    let mut scanner = FaiScanner::new(fasta_path.display().to_string());
    if meta.len() > 0 {
        // SAFETY: Read-only mapping of a local file during indexing.
        let mmap = unsafe { Mmap::map(&file) }.map_err(|e| {
            FaidxError::Io(format!("failed to mmap {}: {e}", fasta_path.display()))
        })?;
        scanner.feed_slice(&mmap)?;
    }
    let records = scanner.finish()?;
    if let Some(idx_path) = index_path {
        write_fai(idx_path, &records)?;
    }
    Ok(records)
}

/// Build `.fai` for either a plain FASTA or a BGZF-compressed FASTA file.
///
/// Automatically detects gzip/BGZF magic bytes and uses parallel `libdeflater`
/// decompression bounded by [`kairyu_mem_budget::detect_defaults`] for BGZF inputs.
pub fn build_fai(
    fasta_path: &Path,
    index_path: Option<&Path>,
) -> Result<Vec<FaiRecord>, FaidxError> {
    let mut file = File::open(fasta_path).map_err(|e| {
        FaidxError::Io(format!("cannot open FASTA {}: {e}", fasta_path.display()))
    })?;
    let mut probe = [0u8; 2];
    let n = file
        .read(&mut probe)
        .map_err(|e| FaidxError::Io(e.to_string()))?;
    drop(file);

    if n >= 2 && is_gzip_magic(&probe) {
        let defs = detect_defaults(None);
        let (recs, _) = build_bgzf_indices(
            fasta_path,
            index_path,
            None,
            defs.cache_bytes,
            Some(defs.bgzf_batch_blocks),
            defs.max_threads,
        )?;
        recs.ok_or_else(|| {
            FaidxError::Indexing("internal error: BGZF .fai builder returned no records".to_string())
        })
    } else {
        build_plain_fai(fasta_path, index_path)
    }
}

/// Extract sequence defline text (without leading `>`) from the byte chunk `[prev_bend .. offset)`.
pub fn defline_from_chunk(chunk: &[u8]) -> String {
    let mut end = chunk.len();
    while end > 0 && (chunk[end - 1] == b'\n' || chunk[end - 1] == b'\r') {
        end -= 1;
    }
    let trimmed = &chunk[..end];
    let last_line = match memchr::memrchr(b'\n', trimmed) {
        Some(pos) => &trimmed[pos + 1..],
        None => trimmed,
    };
    let mut line_end = last_line.len();
    while line_end > 0 && last_line[line_end - 1] == b'\r' {
        line_end -= 1;
    }
    let clean = &last_line[..line_end];
    let without_gt = clean.strip_prefix(b">").unwrap_or(clean);
    String::from_utf8_lossy(without_gt).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scans_lf_crlf_and_chunked_boundaries() {
        let fasta = b">chr1 desc here\nACGTACGT\nACGT\n>chr2\nTTGG\n";
        let mut s = FaiScanner::new("test.fa");
        s.feed_slice(fasta).unwrap();
        let recs = s.finish().unwrap();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].name, "chr1");
        assert_eq!((recs[0].rlen, recs[0].offset, recs[0].lenc, recs[0].lenb), (12, 16, 8, 9));
        assert_eq!(recs[1].name, "chr2");
        assert_eq!((recs[1].rlen, recs[1].offset, recs[1].lenc, recs[1].lenb), (4, 36, 4, 5));

        for step in [1usize, 3, 7, 17] {
            let mut cs = FaiScanner::new("test.fa");
            for chunk in fasta.chunks(step) {
                cs.feed_slice(chunk).unwrap();
            }
            assert_eq!(cs.finish().unwrap(), recs);
        }

        let formatted = format_fai(&recs);
        assert_eq!(parse_fai_str(&formatted).unwrap(), recs);
    }

    #[test]
    fn rejects_inconsistent_line_lengths() {
        let bad = b">chr1\nACGT\nACG\nACGT\n";
        let mut s = FaiScanner::new("bad.fa");
        s.feed_slice(bad).unwrap();
        assert!(s.finish().is_err());
    }
}
