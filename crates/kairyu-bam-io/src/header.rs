//! Pure-Rust BAM header parser and encoder.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufReader, Read, Seek};
use std::path::Path;

use crate::bgzf::BgzfReader;
use crate::BamIoError;

/// One reference sequence entry from the BAM binary reference dictionary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BamReference {
    pub tid: usize,
    pub name: String,
    pub length: u32,
}

/// Parsed BAM header containing raw SAM text, reference dictionary, sort status,
/// `@RG` sample mappings, and the virtual offset of the first alignment record.
#[derive(Debug, Clone)]
pub struct BamHeader {
    pub header_text: Vec<u8>,
    pub references: Vec<BamReference>,
    pub is_coordinate_sorted: bool,
    pub sample_to_read_groups: HashMap<String, HashSet<Vec<u8>>>,
    pub first_record_vpos: Option<u64>,
}

impl BamHeader {
    /// Look up the 0-based target ID (`tid`) for a reference name.
    pub fn tid_of(&self, chrom: &str) -> Option<i32> {
        self.references
            .iter()
            .position(|r| r.name == chrom)
            .map(|i| i as i32)
    }

    /// Return the length in bases of reference `tid`.
    pub fn contig_len(&self, tid: usize) -> Option<u32> {
        self.references.get(tid).map(|r| r.length)
    }

    /// Return the reference name for `tid`.
    pub fn contig_name(&self, tid: usize) -> Option<&str> {
        self.references.get(tid).map(|r| r.name.as_str())
    }

    /// Return the raw SAM header text lossily converted to UTF-8.
    pub fn header_text_str(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(&self.header_text)
    }

    /// Encode this header back to uncompressed BAM binary format.
    pub fn encode_bytes(&self) -> Vec<u8> {
        let refs: Vec<(&str, u32)> = self
            .references
            .iter()
            .map(|r| (r.name.as_str(), r.length))
            .collect();
        encode_bam_header_bytes(&self.header_text, &refs)
    }
}

#[inline]
fn strip_cr(line: &[u8]) -> &[u8] {
    if line.ends_with(b"\r") {
        &line[..line.len() - 1]
    } else {
        line
    }
}

fn parse_sam_header_metadata(
    header_text: &[u8],
) -> (bool, HashMap<String, HashSet<Vec<u8>>>) {
    let mut is_coordinate_sorted = false;
    let mut sample_to_rgs: HashMap<String, HashSet<Vec<u8>>> = HashMap::new();

    for raw_line in header_text.split(|&b| b == b'\n') {
        let line = strip_cr(raw_line);
        if line.starts_with(b"@HD\t") {
            for field in line[4..].split(|&b| b == b'\t') {
                if field == b"SO:coordinate" {
                    is_coordinate_sorted = true;
                }
            }
        } else if line.starts_with(b"@RG\t") {
            let mut rg_id: Option<&[u8]> = None;
            let mut rg_sm: Option<&[u8]> = None;
            for field in line[4..].split(|&b| b == b'\t') {
                if let Some(v) = field.strip_prefix(b"ID:") {
                    rg_id = Some(v);
                } else if let Some(v) = field.strip_prefix(b"SM:") {
                    rg_sm = Some(v);
                }
            }
            if let (Some(id), Some(sm)) = (rg_id, rg_sm) {
                let sm_str = String::from_utf8_lossy(sm).into_owned();
                sample_to_rgs.entry(sm_str).or_default().insert(id.to_vec());
            }
        }
    }

    (is_coordinate_sorted, sample_to_rgs)
}

/// Encode uncompressed BAM header bytes (`BAM\x01`, `l_text`, SAM header text, `n_ref`, refs).
pub fn encode_bam_header_bytes<S: AsRef<str>>(header_text: &[u8], refs: &[(S, u32)]) -> Vec<u8> {
    let mut out = Vec::with_capacity(12 + header_text.len() + refs.len() * 24);
    out.extend_from_slice(b"BAM\x01");
    out.extend_from_slice(&(header_text.len() as u32).to_le_bytes());
    out.extend_from_slice(header_text);
    out.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, len) in refs {
        let nb = name.as_ref().as_bytes();
        out.extend_from_slice(&((nb.len() + 1) as u32).to_le_bytes());
        out.extend_from_slice(nb);
        out.push(0);
        out.extend_from_slice(&len.to_le_bytes());
    }
    out
}

/// Read and parse a BAM header from any seekable BGZF stream starting at offset 0.
pub fn read_bam_header<R: Read + Seek>(file: &mut R) -> Result<BamHeader, BamIoError> {
    let mut stream = BgzfReader::new(file, 1, None, None)?;
    let mut magic = [0u8; 4];
    if !stream.read_exact_bytes(&mut magic, true)? || &magic != b"BAM\x01" {
        return Err(BamIoError::Format(
            "input is not a valid BAM file (missing BAM\\x01 magic)".to_string(),
        ));
    }

    let mut u32_buf = [0u8; 4];
    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(BamIoError::Format("truncated BAM header l_text".to_string()));
    }
    let l_text = u32::from_le_bytes(u32_buf) as usize;
    let mut header_text = vec![0u8; l_text];
    if l_text > 0 && !stream.read_exact_bytes(&mut header_text, true)? {
        return Err(BamIoError::Format("truncated BAM header text".to_string()));
    }
    while header_text.last() == Some(&0) {
        header_text.pop();
    }

    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(BamIoError::Format("truncated BAM header n_ref".to_string()));
    }
    let n_ref = u32::from_le_bytes(u32_buf) as usize;
    let mut references = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::new();
    for tid in 0..n_ref {
        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(BamIoError::Format(
                "truncated BAM reference l_name".to_string(),
            ));
        }
        let l_name = u32::from_le_bytes(u32_buf) as usize;
        name_buf.resize(l_name, 0);
        if !stream.read_exact_bytes(&mut name_buf, true)? {
            return Err(BamIoError::Format(
                "truncated BAM reference name".to_string(),
            ));
        }
        let clean = match memchr::memchr(0, &name_buf) {
            Some(pos) => &name_buf[..pos],
            None => &name_buf[..],
        };
        let name = String::from_utf8_lossy(clean).into_owned();

        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(BamIoError::Format(
                "truncated BAM reference l_ref".to_string(),
            ));
        }
        let length = u32::from_le_bytes(u32_buf);
        references.push(BamReference { tid, name, length });
    }

    let first_record_vpos = stream.current_vpos()?;
    let (is_coordinate_sorted, sample_to_read_groups) = parse_sam_header_metadata(&header_text);

    Ok(BamHeader {
        header_text,
        references,
        is_coordinate_sorted,
        sample_to_read_groups,
        first_record_vpos,
    })
}

/// Open a local BAM file and parse its header.
pub fn read_bam_header_from_path(path: &Path) -> Result<BamHeader, BamIoError> {
    let f = File::open(path)
        .map_err(|e| BamIoError::Io(format!("failed to open BAM {}: {e}", path.display())))?;
    let mut reader = BufReader::with_capacity(64 * 1024, f);
    read_bam_header(&mut reader)
}
