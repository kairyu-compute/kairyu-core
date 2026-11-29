//! Zero-copy `memmap2` plain FASTA reader (with transparent BGZF dispatch) exposing
//! `fetch()`, `fetch_many()`, `iter_fetch_many()`, and `windowed_iter()`.

use std::collections::HashMap;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use kairyu_mem_budget::{detect_defaults, AccountedBudgetPool};
use memmap2::Mmap;
use rayon::prelude::*;

use crate::bgzf::{is_gzip_magic, BgzfFastaReader, CacheStats};
use crate::fai::{build_plain_fai, read_fai, FaiRecord};
use crate::{run_bounded, FaidxError};

enum FastaBacking {
    Plain {
        mmap: Option<Mmap>,
        records: Vec<FaiRecord>,
        by_name: HashMap<String, usize>,
        max_threads: usize,
    },
    Bgzf(Box<BgzfFastaReader>),
}

/// Zero-copy `memmap2` plain FASTA reader with transparent BGZF fallback.
pub struct IndexedFasta {
    backing: FastaBacking,
    default_chunk_size: usize,
}

fn fai_companion(path: &Path) -> PathBuf {
    let mut os = path.as_os_str().to_os_string();
    os.push(".fai");
    PathBuf::from(os)
}

impl IndexedFasta {
    /// Open a plain or BGZF-compressed FASTA file, automatically sizing cache and
    /// chunk defaults from [`kairyu_mem_budget::detect_defaults`].
    pub fn open(path: &Path) -> Result<Self, FaidxError> {
        Self::open_with_budget(path, None)
    }

    /// Open a plain or BGZF-compressed FASTA file with an optional explicit byte budget.
    pub fn open_with_budget(path: &Path, budget_bytes: Option<u64>) -> Result<Self, FaidxError> {
        let mut f = File::open(path)
            .map_err(|e| FaidxError::Io(format!("cannot open FASTA {}: {e}", path.display())))?;
        let mut probe = [0u8; 2];
        let n = f
            .read(&mut probe)
            .map_err(|e| FaidxError::Io(e.to_string()))?;
        drop(f);

        let defs = detect_defaults(budget_bytes);
        if n >= 2 && is_gzip_magic(&probe) {
            let bgzf = BgzfFastaReader::open_with_budget(path, budget_bytes, Some(defs.max_threads))?;
            Ok(Self {
                backing: FastaBacking::Bgzf(Box::new(bgzf)),
                default_chunk_size: defs.chunk_size,
            })
        } else {
            Self::open_plain_configured(path, defs.max_threads, defs.chunk_size)
        }
    }

    /// Open a plain uncompressed FASTA file via zero-copy read-only `memmap2`.
    pub fn open_plain(path: &Path) -> Result<Self, FaidxError> {
        let defs = detect_defaults(None);
        Self::open_plain_configured(path, defs.max_threads, defs.chunk_size)
    }

    /// Open a BGZF-compressed FASTA file bound to a shared [`AccountedBudgetPool`].
    pub fn open_bgzf_with_pool(
        path: &Path,
        pool: Arc<AccountedBudgetPool>,
        max_threads: Option<usize>,
    ) -> Result<Self, FaidxError> {
        let defs = detect_defaults(Some(pool.limit_bytes() as u64));
        let bgzf = BgzfFastaReader::open_with_pool(path, pool, max_threads)?;
        Ok(Self {
            backing: FastaBacking::Bgzf(Box::new(bgzf)),
            default_chunk_size: defs.chunk_size,
        })
    }

    fn open_plain_configured(
        path: &Path,
        max_threads: usize,
        default_chunk_size: usize,
    ) -> Result<Self, FaidxError> {
        let file = File::open(path)
            .map_err(|e| FaidxError::Io(format!("cannot open FASTA {}: {e}", path.display())))?;
        let meta = file
            .metadata()
            .map_err(|e| FaidxError::Io(e.to_string()))?;
        let mmap = if meta.len() > 0 {
            // SAFETY: Read-only mapping of local immutable FASTA file.
            Some(unsafe { Mmap::map(&file) }.map_err(|e| {
                FaidxError::Io(format!("failed to mmap {}: {e}", path.display()))
            })?)
        } else {
            None
        };

        let fai_path = fai_companion(path);
        let records = if fai_path.is_file() {
            read_fai(&fai_path)?
        } else {
            build_plain_fai(path, None)?
        };
        let mut by_name = HashMap::with_capacity(records.len());
        for (i, r) in records.iter().enumerate() {
            by_name.insert(r.name.clone(), i);
        }

        Ok(Self {
            backing: FastaBacking::Plain {
                mmap,
                records,
                by_name,
                max_threads: max_threads.clamp(1, 16),
            },
            default_chunk_size,
        })
    }

    #[inline]
    pub fn is_bgzf(&self) -> bool {
        matches!(self.backing, FastaBacking::Bgzf(_))
    }

    #[inline]
    pub fn records(&self) -> &[FaiRecord] {
        match &self.backing {
            FastaBacking::Plain { records, .. } => records,
            FastaBacking::Bgzf(bgzf) => bgzf.records(),
        }
    }

    #[inline]
    pub fn get_record(&self, name: &str) -> Option<&FaiRecord> {
        match &self.backing {
            FastaBacking::Plain {
                records, by_name, ..
            } => by_name.get(name).map(|&idx| &records[idx]),
            FastaBacking::Bgzf(bgzf) => bgzf.get_record(name),
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.records().len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.records().is_empty()
    }

    #[inline]
    pub fn default_chunk_size(&self) -> usize {
        self.default_chunk_size
    }

    pub fn cache_stats(&self) -> Option<CacheStats> {
        match &self.backing {
            FastaBacking::Plain { .. } => None,
            FastaBacking::Bgzf(bgzf) => Some(bgzf.cache_stats()),
        }
    }

    /// Fetch 0-based half-open slice `[start, end)` from contig `name`.
    pub fn fetch(&self, name: &str, start: u64, end: u64) -> Result<Vec<u8>, FaidxError> {
        match &self.backing {
            FastaBacking::Plain {
                mmap,
                records,
                by_name,
                ..
            } => {
                let &idx = by_name.get(name).ok_or_else(|| {
                    FaidxError::Fetch(format!("sequence '{name}' not found in index"))
                })?;
                let rec = &records[idx];
                if end < start {
                    return Err(FaidxError::Fetch(format!(
                        "invalid coordinates start={start} > end={end} on '{name}'"
                    )));
                }
                if end > rec.rlen {
                    return Err(FaidxError::Fetch(format!(
                        "end coordinate {end} exceeds length {} of '{name}'",
                        rec.rlen
                    )));
                }
                let mut out = Vec::with_capacity((end - start) as usize);
                if let Some(ref map) = mmap {
                    extract_plain_slice(map, rec, start, end, &mut out);
                }
                Ok(out)
            }
            FastaBacking::Bgzf(bgzf) => bgzf.fetch(name, start, end),
        }
    }

    /// Fetch 1-based inclusive slice `[start_1based, end_1based]` (matching `samtools faidx`).
    pub fn fetch_1based(
        &self,
        name: &str,
        start_1based: u64,
        end_1based: u64,
    ) -> Result<Vec<u8>, FaidxError> {
        if start_1based == 0 || end_1based < start_1based {
            return Err(FaidxError::Fetch(format!(
                "invalid 1-based coordinates {name}:{start_1based}-{end_1based}"
            )));
        }
        self.fetch(name, start_1based - 1, end_1based)
    }

    /// Batch-fetch 0-based half-open regions `[start, end)` preserving input order.
    pub fn fetch_many<S: AsRef<str> + Sync>(
        &self,
        regions: &[(S, u64, u64)],
    ) -> Result<Vec<Vec<u8>>, FaidxError> {
        match &self.backing {
            FastaBacking::Plain {
                mmap,
                records,
                by_name,
                max_threads,
            } => {
                if regions.is_empty() {
                    return Ok(Vec::new());
                }
                let mut resolved = Vec::with_capacity(regions.len());
                for (name_ref, start, end) in regions {
                    let name = name_ref.as_ref();
                    let &idx = by_name.get(name).ok_or_else(|| {
                        FaidxError::Fetch(format!("sequence '{name}' not found in index"))
                    })?;
                    let rec = &records[idx];
                    if *end < *start || *end > rec.rlen {
                        return Err(FaidxError::Fetch(format!(
                            "invalid range {name}:{start}-{end} (contig len {})",
                            rec.rlen
                        )));
                    }
                    resolved.push((idx, *start, *end));
                }
                let slice: &[u8] = mmap.as_deref().unwrap_or(&[]);
                let extract = |&(idx, start, end): &(usize, u64, u64)| -> Vec<u8> {
                    let mut out = Vec::with_capacity((end - start) as usize);
                    extract_plain_slice(slice, &records[idx], start, end, &mut out);
                    out
                };
                if resolved.len() >= 512 && *max_threads > 1 {
                    Ok(run_bounded(*max_threads, resolved.len() / 256, || {
                        resolved.par_iter().map(extract).collect()
                    }))
                } else {
                    Ok(resolved.iter().map(extract).collect())
                }
            }
            FastaBacking::Bgzf(bgzf) => bgzf.fetch_many(regions),
        }
    }

    /// Stream regions in bounded chunks of `chunk_size` (0 uses [`Self::default_chunk_size`]),
    /// avoiding materializing all sequences at once.
    pub fn iter_fetch_many<'a, S: AsRef<str> + Sync>(
        &'a self,
        regions: &'a [(S, u64, u64)],
        chunk_size: usize,
    ) -> FetchManyIter<'a, S> {
        let effective = if chunk_size == 0 {
            self.default_chunk_size.max(1)
        } else {
            chunk_size
        };
        FetchManyIter {
            fasta: self,
            regions,
            chunk_size: effective,
            cursor: 0,
            buffered: Vec::new(),
            buf_pos: 0,
        }
    }

    /// Iterate over fixed or sliding 0-based half-open windows across contig `name`.
    pub fn windowed_iter<'a>(
        &'a self,
        name: &str,
        window_size: u64,
        step: u64,
    ) -> Result<WindowedIter<'a>, FaidxError> {
        if window_size == 0 || step == 0 {
            return Err(FaidxError::Fetch(
                "window_size and step must both be > 0".to_string(),
            ));
        }
        let rec = self
            .get_record(name)
            .ok_or_else(|| FaidxError::Fetch(format!("sequence '{name}' not found in index")))?;
        Ok(WindowedIter {
            fasta: self,
            chrom: rec.name.clone(),
            contig_len: rec.rlen,
            window_size,
            step,
            pos: 0,
        })
    }
}

/// Streaming chunked iterator returned by [`IndexedFasta::iter_fetch_many`].
pub struct FetchManyIter<'a, S: AsRef<str> + Sync> {
    fasta: &'a IndexedFasta,
    regions: &'a [(S, u64, u64)],
    chunk_size: usize,
    cursor: usize,
    buffered: Vec<Vec<u8>>,
    buf_pos: usize,
}

impl<'a, S: AsRef<str> + Sync> Iterator for FetchManyIter<'a, S> {
    type Item = Result<Vec<u8>, FaidxError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.buf_pos < self.buffered.len() {
            let seq = std::mem::take(&mut self.buffered[self.buf_pos]);
            self.buf_pos += 1;
            return Some(Ok(seq));
        }
        if self.cursor >= self.regions.len() {
            return None;
        }
        let end = (self.cursor + self.chunk_size).min(self.regions.len());
        let batch = &self.regions[self.cursor..end];
        self.cursor = end;
        match self.fasta.fetch_many(batch) {
            Ok(items) => {
                self.buffered = items;
                self.buf_pos = 0;
                if self.buffered.is_empty() {
                    None
                } else {
                    let seq = std::mem::take(&mut self.buffered[0]);
                    self.buf_pos = 1;
                    Some(Ok(seq))
                }
            }
            Err(e) => {
                self.cursor = self.regions.len();
                Some(Err(e))
            }
        }
    }
}

/// One genomic window yielded by [`WindowedIter`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowSlice {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub seq: Vec<u8>,
}

/// Sliding or tiled window iterator over a contig returned by [`IndexedFasta::windowed_iter`].
pub struct WindowedIter<'a> {
    fasta: &'a IndexedFasta,
    chrom: String,
    contig_len: u64,
    window_size: u64,
    step: u64,
    pos: u64,
}

impl<'a> Iterator for WindowedIter<'a> {
    type Item = Result<WindowSlice, FaidxError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.pos >= self.contig_len {
            return None;
        }
        let start = self.pos;
        let end = start.saturating_add(self.window_size).min(self.contig_len);
        self.pos = self.pos.saturating_add(self.step);
        match self.fasta.fetch(&self.chrom, start, end) {
            Ok(seq) => Some(Ok(WindowSlice {
                chrom: self.chrom.clone(),
                start,
                end,
                seq,
            })),
            Err(e) => {
                self.pos = self.contig_len;
                Some(Err(e))
            }
        }
    }
}

#[inline]
fn extract_plain_slice(
    mmap: &[u8],
    rec: &FaiRecord,
    start0: u64,
    end0: u64,
    out: &mut Vec<u8>,
) {
    if start0 >= end0 || rec.lenc == 0 {
        return;
    }
    let lenc = rec.lenc;
    let lenb = rec.lenb;
    let l0 = start0 / lenc;
    let c0 = start0 % lenc;
    let l1 = (end0 - 1) / lenc;
    let c1 = (end0 - 1) % lenc;

    let b_first = (rec.offset + l0 * lenb + c0) as usize;
    let b_last_end = (rec.offset + l1 * lenb + c1 + 1) as usize;

    if lenb >= lenc && b_last_end <= mmap.len() {
        if l0 == l1 {
            out.extend_from_slice(&mmap[b_first..b_last_end]);
        } else {
            let lenc_usize = lenc as usize;
            let lenb_usize = lenb as usize;
            let first_line_end = (rec.offset + l0 * lenb + lenc) as usize;
            out.extend_from_slice(&mmap[b_first..first_line_end]);

            let mut base = (rec.offset + (l0 + 1) * lenb) as usize;
            for _ in (l0 + 1)..l1 {
                out.extend_from_slice(&mmap[base..base + lenc_usize]);
                base += lenb_usize;
            }

            let last_take = (c1 + 1) as usize;
            out.extend_from_slice(&mmap[base..base + last_take]);
        }
    } else {
        let safe_start = b_first.min(mmap.len());
        let safe_end = (rec.bend as usize).min(mmap.len()).min(b_last_end);
        if safe_start < safe_end {
            for &b in &mmap[safe_start..safe_end] {
                if b != b'\n' && b != b'\r' {
                    out.push(b);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::complement::reverse_complement;

    #[test]
    fn plain_fasta_fetch_iter_and_windowed() {
        let dir = std::env::temp_dir().join(format!("kairyu_faidx_plain_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let fa = dir.join("sample.fa");
        std::fs::write(
            &fa,
            b">chr1 desc\nACGTACGTAC\nGGTTAACCGG\nTTAA\n>chr2\r\nacgt\r\nNN\r\n",
        )
        .unwrap();

        let reader = IndexedFasta::open(&fa).unwrap();
        assert!(!reader.is_bgzf());
        assert_eq!(reader.len(), 2);

        assert_eq!(reader.fetch("chr1", 0, 10).unwrap(), b"ACGTACGTAC");
        assert_eq!(reader.fetch_1based("chr1", 8, 24).unwrap(), b"TACGGTTAACCGGTTAA");
        assert_eq!(
            reverse_complement(&reader.fetch("chr2", 0, 6).unwrap()).unwrap(),
            b"NNacgt"
        );

        let regions = vec![("chr1", 0u64, 10u64), ("chr1", 7, 24), ("chr2", 0, 6)];
        let batch = reader.fetch_many(&regions).unwrap();
        let streamed: Vec<Vec<u8>> = reader
            .iter_fetch_many(&regions, 2)
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(batch, streamed);

        let windows: Vec<WindowSlice> = reader
            .windowed_iter("chr1", 10, 8)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(windows.len(), 3);
        assert_eq!((windows[0].start, windows[0].end), (0, 10));
        assert_eq!((windows[1].start, windows[1].end), (8, 18));
        assert_eq!((windows[2].start, windows[2].end), (16, 24));
        assert_eq!(windows[2].seq, b"CCGGTTAA");

        let _ = std::fs::remove_dir_all(&dir);
    }
}
