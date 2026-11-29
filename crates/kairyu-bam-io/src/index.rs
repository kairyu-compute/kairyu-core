//! Pure-Rust BAI (`BAI\x01`) meta-bin statistics and region chunk reader (zero `libhts`).

use std::collections::HashMap;
use std::fmt;
use std::path::{Path, PathBuf};

use crate::header::BamHeader;
use crate::BamIoError;

/// BAI meta pseudo-bin ID (`((1 << (3 * (5 + 1))) - 1) / 7 + 1 = 37450`).
pub const BAI_META_BIN: u32 = 37_450;
const BAI_MIN_SHIFT: u32 = 14;
const BAI_DEPTH: u32 = 5;
const CHUNK_COALESCE_GAP_BYTES: u64 = 262_144;

/// Coalesced BGZF virtual-offset span for region seeking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VirtualChunk {
    pub start_coff: u64,
    pub start_uoff: u16,
    pub end_vpos: u64,
}

impl VirtualChunk {
    #[inline]
    pub const fn start_vpos(&self) -> u64 {
        (self.start_coff << 16) | (self.start_uoff as u64)
    }
}

/// Per-reference meta-bin statistics stored in BAI pseudo-bin `37450`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct BaiRefStats {
    pub mapped: u64,
    pub unmapped: u64,
    pub first_vpos: u64,
    pub last_vpos: u64,
}

/// Single reference row matching `samtools idxstats` tab-delimited columns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdxStatsRow {
    pub name: String,
    pub length: u32,
    pub mapped: u64,
    pub unmapped: u64,
}

/// Full `idxstats` table combining [`BamHeader`] reference names/lengths with [`BaiIndex`] counts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdxStats {
    pub rows: Vec<IdxStatsRow>,
    pub n_no_coor: u64,
}

impl fmt::Display for IdxStats {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for row in &self.rows {
            writeln!(
                f,
                "{}\t{}\t{}\t{}",
                row.name, row.length, row.mapped, row.unmapped
            )?;
        }
        writeln!(f, "*\t0\t0\t{}", self.n_no_coor)
    }
}

#[derive(Debug, Clone)]
struct BaiRefEntry {
    bins: HashMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    stats: BaiRefStats,
}

/// Loaded native `BAI\x01` index supporting O(1) meta-bin statistics and region chunk queries.
#[derive(Debug, Clone)]
pub struct BaiIndex {
    refs: Vec<BaiRefEntry>,
    n_no_coor: u64,
}

impl BaiIndex {
    /// Parse raw `BAI\x01` bytes into a [`BaiIndex`].
    pub fn from_bytes(data: &[u8]) -> Result<Self, BamIoError> {
        if data.len() < 8 || &data[0..4] != b"BAI\x01" {
            return Err(BamIoError::Format(
                "invalid BAI magic (expected BAI\\x01)".to_string(),
            ));
        }
        let mut pos = 4usize;
        let n_ref = read_u32_le(data, &mut pos)? as usize;
        let mut refs = Vec::with_capacity(n_ref);

        for _ in 0..n_ref {
            let n_bin = read_u32_le(data, &mut pos)? as usize;
            let mut bins = HashMap::with_capacity(n_bin);
            let mut stats = BaiRefStats::default();

            for _ in 0..n_bin {
                let bin_id = read_u32_le(data, &mut pos)?;
                let n_chunk = read_u32_le(data, &mut pos)? as usize;
                let mut chunks = Vec::with_capacity(n_chunk);
                for _ in 0..n_chunk {
                    let beg = read_u64_le(data, &mut pos)?;
                    let end = read_u64_le(data, &mut pos)?;
                    chunks.push((beg, end));
                }
                if bin_id == BAI_META_BIN && chunks.len() >= 2 {
                    stats = BaiRefStats {
                        first_vpos: chunks[0].0,
                        last_vpos: chunks[0].1,
                        mapped: chunks[1].0,
                        unmapped: chunks[1].1,
                    };
                } else {
                    bins.insert(bin_id, chunks);
                }
            }

            let n_intv = read_u32_le(data, &mut pos)? as usize;
            let mut linear = Vec::with_capacity(n_intv);
            for _ in 0..n_intv {
                linear.push(read_u64_le(data, &mut pos)?);
            }
            refs.push(BaiRefEntry {
                bins,
                linear,
                stats,
            });
        }

        let n_no_coor = if pos + 8 <= data.len() {
            read_u64_le(data, &mut pos)?
        } else {
            0
        };

        Ok(Self { refs, n_no_coor })
    }

    /// Read and parse a `.bai` file from disk.
    pub fn from_path(path: &Path) -> Result<Self, BamIoError> {
        let bytes = std::fs::read(path)
            .map_err(|e| BamIoError::Io(format!("failed to read BAI {}: {e}", path.display())))?;
        Self::from_bytes(&bytes)
    }

    /// Locate and load `<bam>.bai` or `<bam_without_ext>.bai` for a BAM file.
    pub fn load_for_bam(bam_path: &Path) -> Result<Self, BamIoError> {
        let bam_str = bam_path.to_string_lossy();
        let mut candidates = Vec::with_capacity(2);
        candidates.push(PathBuf::from(format!("{bam_str}.bai")));
        if let Some(stem) = bam_str.strip_suffix(".bam") {
            candidates.push(PathBuf::from(format!("{stem}.bai")));
        }
        for path in candidates {
            if path.is_file() {
                return Self::from_path(&path);
            }
        }
        Err(BamIoError::NotIndexed(format!(
            "no .bai index found for {}",
            bam_path.display()
        )))
    }

    /// Number of reference sequences recorded in the BAI index.
    #[inline]
    pub fn n_refs(&self) -> usize {
        self.refs.len()
    }

    /// Return meta-bin `(mapped, unmapped, first_vpos, last_vpos)` stats for reference `tid`.
    #[inline]
    pub fn ref_stats(&self, tid: usize) -> Option<BaiRefStats> {
        self.refs.get(tid).map(|r| r.stats)
    }

    /// Number of unplaced unmapped reads (`n_no_coor`) stored at the tail of the BAI file.
    #[inline]
    pub fn n_no_coor(&self) -> u64 {
        self.n_no_coor
    }

    /// Build exact `samtools idxstats` summary by pairing this index with a [`BamHeader`].
    pub fn idxstats(&self, header: &BamHeader) -> Result<IdxStats, BamIoError> {
        if header.references.len() != self.refs.len() {
            return Err(BamIoError::Format(format!(
                "BAM header has {} references, but BAI has {}",
                header.references.len(),
                self.refs.len()
            )));
        }
        let rows = header
            .references
            .iter()
            .zip(&self.refs)
            .map(|(r, entry)| IdxStatsRow {
                name: r.name.clone(),
                length: r.length,
                mapped: entry.stats.mapped,
                unmapped: entry.stats.unmapped,
            })
            .collect();
        Ok(IdxStats {
            rows,
            n_no_coor: self.n_no_coor,
        })
    }

    /// Return coalesced virtual chunks covering an entire reference sequence.
    pub fn contig_chunks(&self, tid: usize) -> Vec<VirtualChunk> {
        let Some(ref_entry) = self.refs.get(tid) else {
            return Vec::new();
        };
        let mut raw = Vec::new();
        for chunks in ref_entry.bins.values() {
            raw.extend_from_slice(chunks);
        }
        coalesce_chunks(raw)
    }

    /// Query coalesced virtual chunks overlapping 0-based half-open `[start_0based, end_0based)`.
    pub fn query_chunks(
        &self,
        tid: usize,
        start_0based: u32,
        end_0based: Option<u32>,
        contig_len: u32,
    ) -> Vec<VirtualChunk> {
        let Some(ref_entry) = self.refs.get(tid) else {
            return Vec::new();
        };
        if start_0based == 0 && end_0based.is_none() {
            return self.contig_chunks(tid);
        }

        let max_coord: u32 = (1u64 << (BAI_MIN_SHIFT + 3 * BAI_DEPTH)) as u32;
        let stop = end_0based
            .unwrap_or(contig_len)
            .min(contig_len)
            .min(max_coord);
        if stop == 0 || start_0based >= stop {
            return Vec::new();
        }
        let beg = start_0based as u64;
        let end = (stop as u64) - 1;

        let lin_idx = (beg >> BAI_MIN_SHIFT) as usize;
        let min_off = ref_entry.linear.get(lin_idx).copied().unwrap_or(0);

        let mut raw = Vec::new();
        for level in 0..=BAI_DEPTH {
            let t = ((1u64 << (3 * level)) - 1) / 7;
            let shift = BAI_MIN_SHIFT + 3 * (BAI_DEPTH - level);
            let b_start = (t + (beg >> shift)) as u32;
            let b_end = (t + (end >> shift)) as u32;
            for b in b_start..=b_end {
                if let Some(chunks) = ref_entry.bins.get(&b) {
                    for &(cbeg, cend) in chunks {
                        if min_off == 0 || cend > min_off {
                            raw.push((cbeg, cend));
                        }
                    }
                }
            }
        }
        coalesce_chunks(raw)
    }
}

fn read_u32_le(data: &[u8], pos: &mut usize) -> Result<u32, BamIoError> {
    if *pos + 4 > data.len() {
        return Err(BamIoError::Format("truncated BAI u32".to_string()));
    }
    let v = u32::from_le_bytes([data[*pos], data[*pos + 1], data[*pos + 2], data[*pos + 3]]);
    *pos += 4;
    Ok(v)
}

fn read_u64_le(data: &[u8], pos: &mut usize) -> Result<u64, BamIoError> {
    if *pos + 8 > data.len() {
        return Err(BamIoError::Format("truncated BAI u64".to_string()));
    }
    let v = u64::from_le_bytes([
        data[*pos],
        data[*pos + 1],
        data[*pos + 2],
        data[*pos + 3],
        data[*pos + 4],
        data[*pos + 5],
        data[*pos + 6],
        data[*pos + 7],
    ]);
    *pos += 8;
    Ok(v)
}

fn coalesce_chunks(mut chunks: Vec<(u64, u64)>) -> Vec<VirtualChunk> {
    if chunks.is_empty() {
        return Vec::new();
    }
    chunks.sort_unstable_by_key(|&(s, _)| s);
    let mut out: Vec<VirtualChunk> = Vec::with_capacity(chunks.len());
    for (s_vpos, e_vpos) in chunks {
        if e_vpos <= s_vpos {
            continue;
        }
        let s_coff = s_vpos >> 16;
        let s_uoff = (s_vpos & 0xFFFF) as u16;
        if let Some(last) = out.last_mut() {
            let last_end_coff = last.end_vpos >> 16;
            if s_vpos <= last.end_vpos
                || s_coff <= last_end_coff.saturating_add(CHUNK_COALESCE_GAP_BYTES)
            {
                if e_vpos > last.end_vpos {
                    last.end_vpos = e_vpos;
                }
                continue;
            }
        }
        out.push(VirtualChunk {
            start_coff: s_coff,
            start_uoff: s_uoff,
            end_vpos: e_vpos,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_synthetic_bai_meta_bin_and_chunks() {
        let mut raw = Vec::new();
        raw.extend_from_slice(b"BAI\x01");
        raw.extend_from_slice(&1u32.to_le_bytes()); // n_ref
        raw.extend_from_slice(&2u32.to_le_bytes()); // n_bin

        // Leaf bin 4681 covering [0, 16384)
        raw.extend_from_slice(&4681u32.to_le_bytes());
        raw.extend_from_slice(&1u32.to_le_bytes());
        raw.extend_from_slice(&(128u64 << 16).to_le_bytes());
        raw.extend_from_slice(&(512u64 << 16).to_le_bytes());

        // Meta bin 37450
        raw.extend_from_slice(&BAI_META_BIN.to_le_bytes());
        raw.extend_from_slice(&2u32.to_le_bytes());
        raw.extend_from_slice(&(128u64 << 16).to_le_bytes());
        raw.extend_from_slice(&(512u64 << 16).to_le_bytes());
        raw.extend_from_slice(&42u64.to_le_bytes()); // mapped
        raw.extend_from_slice(&3u64.to_le_bytes()); // unmapped

        // Linear index
        raw.extend_from_slice(&1u32.to_le_bytes());
        raw.extend_from_slice(&(128u64 << 16).to_le_bytes());

        // Trailing n_no_coor
        raw.extend_from_slice(&7u64.to_le_bytes());

        let bai = BaiIndex::from_bytes(&raw).unwrap();
        assert_eq!(bai.n_refs(), 1);
        assert_eq!(bai.n_no_coor(), 7);
        let stats = bai.ref_stats(0).unwrap();
        assert_eq!(stats.mapped, 42);
        assert_eq!(stats.unmapped, 3);
        let chunks = bai.query_chunks(0, 100, Some(200), 10_000);
        assert_eq!(chunks.len(), 1);
        assert_eq!(chunks[0].start_coff, 128);
        assert_eq!(chunks[0].end_vpos, 512u64 << 16);
    }
}
