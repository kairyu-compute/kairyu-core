//! High-throughput 36-byte BAM core scanner, exact `samtools flagstat` counters,
//! and filtered streaming [`BamReader`] with optional [`AccountedBudgetPool`] integration.

use std::cell::RefCell;
use std::fs::File;
use std::io::{BufReader, Read, Seek};
use std::path::Path;
use std::sync::Arc;

use kairyu_mem_budget::{AccountedBudgetPool, MemoryController, MemoryReservation};
use libdeflater::Decompressor;
use rayon::prelude::*;

use crate::bgzf::{
    decompress_bgzf_block, parse_bgzf_block_header, BgzfReader, MAX_BGZF_BLOCK_SIZE,
};
use crate::header::{read_bam_header, BamHeader};
use crate::record::{
    BamRecordView, FilterSpec, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL,
    BAM_FREAD1, BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
};
use crate::{build_rayon_pool, BamIoError};

thread_local! {
    static TL_DECOMP: RefCell<Decompressor> = RefCell::new(Decompressor::new());
}

const RAW_BUF_SINGLE_BYTES: usize = 512 * 1024;
const RAW_BUF_MULTI_BYTES: usize = 2 * 1024 * 1024;

/// Minimal 32-byte BAM record core extracted from the 36-byte stream header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BamCoreHeader {
    pub ref_id: i32,
    pub pos: i32,
    pub l_read_name: u8,
    pub mapq: u8,
    pub n_cigar_op: u16,
    pub flag: u16,
    pub l_seq: i32,
    pub next_ref_id: i32,
    pub next_pos: i32,
    pub tlen: i32,
}

/// Visitor invoked on every record's fixed core fields during streaming scans.
pub trait BamCoreVisitor {
    fn on_record(&mut self, core: BamCoreHeader);
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ScannerState {
    HeaderMagic,
    SkipHeaderText { rem: usize },
    HeaderNRef,
    RefNameLen { refs_left: u32 },
    SkipRefBody { rem: usize, refs_left: u32 },
    RecordHeader,
    SkipPayload { rem: usize },
}

/// Zero-copy state machine that skips BAM headers and variable payloads without
/// copying sequence, quality, CIGAR, or auxiliary bytes.
pub struct BamCoreScanner {
    state: ScannerState,
    buf: [u8; 36],
    buf_len: usize,
}

impl Default for BamCoreScanner {
    fn default() -> Self {
        Self::new()
    }
}

impl BamCoreScanner {
    pub fn new() -> Self {
        Self {
            state: ScannerState::HeaderMagic,
            buf: [0u8; 36],
            buf_len: 0,
        }
    }

    #[inline]
    fn collect(&mut self, chunk: &[u8], pos: &mut usize, target: usize) -> bool {
        let need = target - self.buf_len;
        let avail = chunk.len() - *pos;
        let take = need.min(avail);
        self.buf[self.buf_len..self.buf_len + take].copy_from_slice(&chunk[*pos..*pos + take]);
        self.buf_len += take;
        *pos += take;
        self.buf_len == target
    }

    #[inline(always)]
    fn dispatch_core<V: BamCoreVisitor>(
        hdr36: &[u8],
        visitor: &mut V,
    ) -> Result<usize, BamIoError> {
        let block_size = u32::from_le_bytes([hdr36[0], hdr36[1], hdr36[2], hdr36[3]]) as usize;
        if block_size < 32 {
            return Err(BamIoError::Format("BAM record block_size < 32".to_string()));
        }
        let c = &hdr36[4..36];
        let l_read_name = c[8];
        let n_cigar_op = u16::from_le_bytes([c[12], c[13]]);
        let l_seq = i32::from_le_bytes([c[16], c[17], c[18], c[19]]);
        if l_read_name < 1 || l_seq < 0 {
            return Err(BamIoError::Format("invalid BAM core lengths".to_string()));
        }

        let payload_len = (block_size - 32) as u64;
        let l_seq_u64 = l_seq as u64;
        let min_payload = ((n_cigar_op as u64) << 2)
            .saturating_add(l_read_name as u64)
            .saturating_add((l_seq_u64 + 1) >> 1)
            .saturating_add(l_seq_u64);
        if min_payload > payload_len {
            return Err(BamIoError::Format(
                "BAM record payload smaller than declared fields".to_string(),
            ));
        }

        visitor.on_record(BamCoreHeader {
            ref_id: i32::from_le_bytes([c[0], c[1], c[2], c[3]]),
            pos: i32::from_le_bytes([c[4], c[5], c[6], c[7]]),
            l_read_name,
            mapq: c[9],
            n_cigar_op,
            flag: u16::from_le_bytes([c[14], c[15]]),
            l_seq,
            next_ref_id: i32::from_le_bytes([c[20], c[21], c[22], c[23]]),
            next_pos: i32::from_le_bytes([c[24], c[25], c[26], c[27]]),
            tlen: i32::from_le_bytes([c[28], c[29], c[30], c[31]]),
        });
        Ok(block_size - 32)
    }

    #[inline]
    pub fn feed<V: BamCoreVisitor>(
        &mut self,
        chunk: &[u8],
        visitor: &mut V,
    ) -> Result<(), BamIoError> {
        let mut pos = 0usize;
        let len = chunk.len();

        while pos < len {
            match self.state {
                ScannerState::RecordHeader => {
                    if self.buf_len == 0 {
                        while pos + 36 <= len {
                            let payload_rem = Self::dispatch_core(&chunk[pos..pos + 36], visitor)?;
                            pos += 36;
                            if pos + payload_rem <= len {
                                pos += payload_rem;
                            } else {
                                let left = payload_rem - (len - pos);
                                self.state = ScannerState::SkipPayload { rem: left };
                                pos = len;
                                break;
                            }
                        }
                        if pos < len && self.state == ScannerState::RecordHeader {
                            let tail = len - pos;
                            self.buf[..tail].copy_from_slice(&chunk[pos..len]);
                            self.buf_len = tail;
                            pos = len;
                        }
                    } else if self.collect(chunk, &mut pos, 36) {
                        let hdr = self.buf;
                        self.buf_len = 0;
                        let payload_rem = Self::dispatch_core(&hdr, visitor)?;
                        if payload_rem > 0 {
                            self.state = ScannerState::SkipPayload { rem: payload_rem };
                        }
                    }
                }
                ScannerState::SkipPayload { rem } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        self.state = ScannerState::RecordHeader;
                    } else {
                        self.state = ScannerState::SkipPayload { rem: rem - avail };
                        pos = len;
                    }
                }
                ScannerState::HeaderMagic => {
                    if self.collect(chunk, &mut pos, 8) {
                        if &self.buf[0..4] != b"BAM\x01" {
                            return Err(BamIoError::Format(
                                "decompressed stream lacks BAM\\x01 magic".to_string(),
                            ));
                        }
                        let l_text = u32::from_le_bytes([
                            self.buf[4],
                            self.buf[5],
                            self.buf[6],
                            self.buf[7],
                        ]) as usize;
                        self.buf_len = 0;
                        self.state = if l_text == 0 {
                            ScannerState::HeaderNRef
                        } else {
                            ScannerState::SkipHeaderText { rem: l_text }
                        };
                    }
                }
                ScannerState::SkipHeaderText { rem } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        self.state = ScannerState::HeaderNRef;
                    } else {
                        self.state = ScannerState::SkipHeaderText { rem: rem - avail };
                        pos = len;
                    }
                }
                ScannerState::HeaderNRef => {
                    if self.collect(chunk, &mut pos, 4) {
                        let n_ref = u32::from_le_bytes([
                            self.buf[0],
                            self.buf[1],
                            self.buf[2],
                            self.buf[3],
                        ]);
                        self.buf_len = 0;
                        self.state = if n_ref == 0 {
                            ScannerState::RecordHeader
                        } else {
                            ScannerState::RefNameLen { refs_left: n_ref }
                        };
                    }
                }
                ScannerState::RefNameLen { refs_left } => {
                    if self.collect(chunk, &mut pos, 4) {
                        let l_name = u32::from_le_bytes([
                            self.buf[0],
                            self.buf[1],
                            self.buf[2],
                            self.buf[3],
                        ]) as usize;
                        self.buf_len = 0;
                        let body_bytes = l_name
                            .checked_add(4)
                            .ok_or_else(|| BamIoError::Format("l_name overflow".to_string()))?;
                        self.state = ScannerState::SkipRefBody {
                            rem: body_bytes,
                            refs_left,
                        };
                    }
                }
                ScannerState::SkipRefBody { rem, refs_left } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        let next_left = refs_left - 1;
                        self.state = if next_left == 0 {
                            ScannerState::RecordHeader
                        } else {
                            ScannerState::RefNameLen {
                                refs_left: next_left,
                            }
                        };
                    } else {
                        self.state = ScannerState::SkipRefBody {
                            rem: rem - avail,
                            refs_left,
                        };
                        pos = len;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn finish(&self) -> Result<(), BamIoError> {
        if self.state == ScannerState::RecordHeader && self.buf_len == 0 {
            Ok(())
        } else {
            Err(BamIoError::Format(
                "truncated BAM stream before record boundary".to_string(),
            ))
        }
    }
}

#[derive(Clone, Copy)]
struct RawBlockSpan {
    comp_start: usize,
    comp_end: usize,
    isize_hint: usize,
}

fn read_fill(file: &mut File, buf: &mut [u8]) -> Result<usize, BamIoError> {
    let mut got = 0usize;
    while got < buf.len() {
        match file.read(&mut buf[got..]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(BamIoError::Io(format!("read error: {e}"))),
        }
    }
    Ok(got)
}

/// Stream a local BAM file in parallel and invoke `visitor` on every alignment record's
/// fixed core header without allocating or copying per-record data.
pub fn scan_bam_file<V: BamCoreVisitor>(
    path: &Path,
    threads: usize,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
    visitor: &mut V,
) -> Result<(), BamIoError> {
    let mut file = File::open(path)
        .map_err(|e| BamIoError::Io(format!("failed to open {}: {e}", path.display())))?;
    let pool = build_rayon_pool(threads)?;
    let n_threads = pool.as_ref().map_or(1, |p| p.current_num_threads());

    let raw_cap = if pool.is_some() {
        RAW_BUF_MULTI_BYTES
    } else {
        RAW_BUF_SINGLE_BYTES
    };
    let mut max_batch_blocks = if pool.is_some() {
        (n_threads * 32).clamp(32, 128)
    } else {
        32
    };

    // Reserve working memory when an accounted budget pool is provided.
    let _batch_reservation: Option<MemoryReservation> = if let Some(ref bp) = budget_pool {
        let mut chosen_blocks = max_batch_blocks;
        let acquired = loop {
            let need = raw_cap.min(chosen_blocks * 32 * 1024) + chosen_blocks * MAX_BGZF_BLOCK_SIZE;
            if let Some(res) = bp.try_reserve(need) {
                max_batch_blocks = chosen_blocks;
                break res;
            }
            if chosen_blocks <= 1 {
                return Err(BamIoError::BudgetExhausted {
                    requested_bytes: need,
                    limit_bytes: bp.limit_bytes(),
                });
            }
            chosen_blocks = (chosen_blocks / 2).max(1);
        };
        Some(acquired)
    } else {
        None
    };

    let mut raw_buf = vec![0u8; raw_cap];
    let mut raw_cursor = 0usize;
    let mut raw_valid = 0usize;
    let mut eof = false;

    let mut raw_meta: Vec<RawBlockSpan> = Vec::with_capacity(max_batch_blocks);
    let mut decomp_blocks: Vec<(Vec<u8>, usize)> = Vec::new();
    let mut single_decomp = Decompressor::new();
    let mut single_out = vec![0u8; MAX_BGZF_BLOCK_SIZE];
    let mut scanner = BamCoreScanner::new();
    let mut saw_any_block = false;

    loop {
        if !eof && (raw_valid - raw_cursor) < (raw_buf.len() / 2) {
            let tail = raw_valid - raw_cursor;
            if tail > 0 && raw_cursor > 0 {
                raw_buf.copy_within(raw_cursor..raw_valid, 0);
            }
            raw_valid = tail;
            raw_cursor = 0;
            let n = read_fill(&mut file, &mut raw_buf[raw_valid..])?;
            if n == 0 {
                eof = true;
            } else {
                raw_valid += n;
            }
        }

        if raw_cursor == raw_valid {
            break;
        }

        raw_meta.clear();
        let mut scan_pos = raw_cursor;
        while scan_pos < raw_valid && raw_meta.len() < max_batch_blocks {
            match parse_bgzf_block_header(&raw_buf[scan_pos..raw_valid])? {
                Some((bsize, isize_hint)) => {
                    raw_meta.push(RawBlockSpan {
                        comp_start: scan_pos,
                        comp_end: scan_pos + bsize,
                        isize_hint,
                    });
                    scan_pos += bsize;
                }
                None => break,
            }
        }

        if raw_meta.is_empty() {
            if eof {
                return Err(BamIoError::Format(
                    "trailing truncated BGZF block at EOF".to_string(),
                ));
            }
            let tail = raw_valid - raw_cursor;
            if tail > 0 && raw_cursor > 0 {
                raw_buf.copy_within(raw_cursor..raw_valid, 0);
            }
            raw_valid = tail;
            raw_cursor = 0;
            if raw_valid == raw_buf.len() {
                raw_buf.resize(raw_buf.len() + MAX_BGZF_BLOCK_SIZE, 0);
            }
            let n = read_fill(&mut file, &mut raw_buf[raw_valid..])?;
            if n == 0 {
                eof = true;
            } else {
                raw_valid += n;
            }
            continue;
        }
        saw_any_block = true;

        if let Some(ref tp) = pool {
            let n_blocks = raw_meta.len();
            if n_blocks == 1 {
                let m = raw_meta[0];
                let actual = decompress_bgzf_block(
                    &mut single_decomp,
                    &raw_buf[m.comp_start..m.comp_end],
                    m.isize_hint,
                    &mut single_out,
                )?;
                if actual > 0 {
                    scanner.feed(&single_out[..actual], visitor)?;
                }
            } else {
                while decomp_blocks.len() < n_blocks {
                    decomp_blocks.push((vec![0u8; MAX_BGZF_BLOCK_SIZE], 0));
                }
                let raw_slice = &raw_buf[..scan_pos];
                let metas = &raw_meta[..n_blocks];
                let out_slice = &mut decomp_blocks[..n_blocks];
                let chunk_sz = n_blocks.div_ceil(n_threads).max(1);
                let res: Result<(), BamIoError> = tp.install(|| {
                    out_slice
                        .par_chunks_mut(chunk_sz)
                        .enumerate()
                        .try_for_each(|(chunk_idx, out_chunk)| {
                            let base = chunk_idx * chunk_sz;
                            TL_DECOMP.with(|cell| {
                                let mut decomp = cell.borrow_mut();
                                for (j, (buf, actual_len)) in out_chunk.iter_mut().enumerate() {
                                    let m = metas[base + j];
                                    let n = decompress_bgzf_block(
                                        &mut decomp,
                                        &raw_slice[m.comp_start..m.comp_end],
                                        m.isize_hint,
                                        buf,
                                    )?;
                                    *actual_len = n;
                                }
                                Ok(())
                            })
                        })
                });
                res?;
                for (buf, actual_len) in out_slice.iter() {
                    if *actual_len > 0 {
                        scanner.feed(&buf[..*actual_len], visitor)?;
                    }
                }
            }
        } else {
            for &m in &raw_meta {
                let actual = decompress_bgzf_block(
                    &mut single_decomp,
                    &raw_buf[m.comp_start..m.comp_end],
                    m.isize_hint,
                    &mut single_out,
                )?;
                if actual > 0 {
                    scanner.feed(&single_out[..actual], visitor)?;
                }
            }
        }

        raw_cursor = scan_pos;
        if raw_cursor == raw_valid {
            raw_cursor = 0;
            raw_valid = 0;
        }
    }

    if !saw_any_block {
        return Err(BamIoError::Format("empty BGZF input".to_string()));
    }
    scanner.finish()
}

/// Exact `samtools flagstat` counters (`[0]` = QC-passed, `[1]` = QC-failed).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Flagstat {
    pub n_reads: [u64; 2],
    pub n_mapped: [u64; 2],
    pub n_pair_all: [u64; 2],
    pub n_pair_map: [u64; 2],
    pub n_pair_good: [u64; 2],
    pub n_sgltn: [u64; 2],
    pub n_read1: [u64; 2],
    pub n_read2: [u64; 2],
    pub n_dup: [u64; 2],
    pub n_diffchr: [u64; 2],
    pub n_diffhigh: [u64; 2],
    pub n_secondary: [u64; 2],
    pub n_supp: [u64; 2],
    pub n_primary: [u64; 2],
    pub n_pmapped: [u64; 2],
    pub n_pdup: [u64; 2],
}

impl BamCoreVisitor for Flagstat {
    #[inline(always)]
    fn on_record(&mut self, core: BamCoreHeader) {
        let flag = core.flag;
        let w = usize::from((flag & BAM_FQCFAIL) != 0);
        self.n_reads[w] += 1;
        if (flag & BAM_FSECONDARY) != 0 {
            self.n_secondary[w] += 1;
        } else if (flag & BAM_FSUPPLEMENTARY) != 0 {
            self.n_supp[w] += 1;
        } else {
            self.n_primary[w] += 1;
            if (flag & BAM_FPAIRED) != 0 {
                self.n_pair_all[w] += 1;
                if (flag & BAM_FPROPER_PAIR) != 0 && (flag & BAM_FUNMAP) == 0 {
                    self.n_pair_good[w] += 1;
                }
                if (flag & BAM_FREAD1) != 0 {
                    self.n_read1[w] += 1;
                }
                if (flag & BAM_FREAD2) != 0 {
                    self.n_read2[w] += 1;
                }
                if (flag & BAM_FMUNMAP) != 0 && (flag & BAM_FUNMAP) == 0 {
                    self.n_sgltn[w] += 1;
                }
                if (flag & BAM_FUNMAP) == 0 && (flag & BAM_FMUNMAP) == 0 {
                    self.n_pair_map[w] += 1;
                    if core.next_ref_id != core.ref_id {
                        self.n_diffchr[w] += 1;
                        if core.mapq >= 5 {
                            self.n_diffhigh[w] += 1;
                        }
                    }
                }
            }
            if (flag & BAM_FUNMAP) == 0 {
                self.n_pmapped[w] += 1;
            }
            if (flag & BAM_FDUP) != 0 {
                self.n_pdup[w] += 1;
            }
        }
        if (flag & BAM_FUNMAP) == 0 {
            self.n_mapped[w] += 1;
        }
        if (flag & BAM_FDUP) != 0 {
            self.n_dup[w] += 1;
        }
    }
}

/// Compute exact `samtools flagstat` summary for a local BAM file.
pub fn flagstat_bam_path(
    path: &Path,
    threads: usize,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
) -> Result<Flagstat, BamIoError> {
    let mut stats = Flagstat::default();
    scan_bam_file(path, threads, budget_pool, &mut stats)?;
    Ok(stats)
}

struct FilterCounter {
    filter: FilterSpec,
    count: u64,
}

impl BamCoreVisitor for FilterCounter {
    #[inline(always)]
    fn on_record(&mut self, core: BamCoreHeader) {
        if self.filter.matches_header(core.flag, core.mapq) {
            self.count += 1;
        }
    }
}

/// Count BAM records matching `filter` using zero-copy 36-byte core scanning.
pub fn count_bam_path(
    path: &Path,
    filter: FilterSpec,
    threads: usize,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
) -> Result<u64, BamIoError> {
    let mut counter = FilterCounter { filter, count: 0 };
    scan_bam_file(path, threads, budget_pool, &mut counter)?;
    Ok(counter.count)
}

/// High-level streaming BAM reader with boundary [`FilterSpec`] pre-filtering and
/// zero-copy [`BamRecordView`] iteration.
pub struct BamReader<R: Read + Seek> {
    header: BamHeader,
    stream: BgzfReader<R>,
    filter: FilterSpec,
    end_vpos: u64,
}

impl BamReader<BufReader<File>> {
    /// Open a local BAM file with optional parallel decompression and memory budget pool.
    pub fn open(
        path: &Path,
        threads: usize,
        filter: FilterSpec,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, BamIoError> {
        let f = File::open(path)
            .map_err(|e| BamIoError::Io(format!("failed to open {}: {e}", path.display())))?;
        let reader = BufReader::with_capacity(256 * 1024, f);
        Self::from_reader(reader, threads, filter, budget_pool)
    }
}

impl<R: Read + Seek> BamReader<R> {
    /// Construct a [`BamReader`] over any seekable byte stream.
    pub fn from_reader(
        mut reader: R,
        threads: usize,
        filter: FilterSpec,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, BamIoError> {
        let header = read_bam_header(&mut reader)?;
        let pool = build_rayon_pool(threads)?.map(Arc::new);
        let batch_blocks = match pool {
            Some(ref p) => (p.current_num_threads() * 16).clamp(16, 128),
            None => 4,
        };
        let start_vpos = header.first_record_vpos.unwrap_or(0);
        let stream = BgzfReader::at_virtual_offset(
            reader,
            start_vpos,
            None,
            batch_blocks,
            pool,
            budget_pool,
        )?;
        Ok(Self {
            header,
            stream,
            filter,
            end_vpos: u64::MAX,
        })
    }

    #[inline]
    pub fn header(&self) -> &BamHeader {
        &self.header
    }

    #[inline]
    pub fn filter(&self) -> FilterSpec {
        self.filter
    }

    #[inline]
    pub fn set_filter(&mut self, filter: FilterSpec) {
        self.filter = filter;
    }

    /// Seek to a virtual offset span `[start_vpos, end_vpos)` (such as a [`crate::VirtualChunk`]).
    pub fn seek_virtual_range(
        &mut self,
        start_vpos: u64,
        end_vpos: Option<u64>,
    ) -> Result<(), BamIoError> {
        self.end_vpos = end_vpos.unwrap_or(u64::MAX);
        self.stream.seek_virtual_offset(start_vpos, end_vpos)
    }

    /// Advance to the next record passing [`FilterSpec`], pre-filtering raw bytes BEFORE
    /// constructing [`BamRecordView`].
    pub fn next_record<'s>(
        &'s mut self,
        scratch: &'s mut Vec<u8>,
    ) -> Result<Option<BamRecordView<'s>>, BamIoError> {
        if self.header.first_record_vpos.is_none() && self.end_vpos == u64::MAX {
            return Ok(None);
        }
        // We cannot return a borrow across loop iterations with NLL unless we check raw bytes
        // in a separate step or borrow cleanly; loop using raw slice copy only on cross-block.
        loop {
            let Some(vpos) = self.stream.current_vpos()? else {
                return Ok(None);
            };
            if vpos >= self.end_vpos {
                return Ok(None);
            }
            // Peek and pre-filter in-place without materializing anything when rejected.
            let mut sz_bytes = [0u8; 4];
            if !self.stream.read_exact_bytes(&mut sz_bytes, true)? {
                return Ok(None);
            }
            let bsz = u32::from_le_bytes(sz_bytes) as usize;
            scratch.resize(bsz, 0);
            if !self.stream.read_exact_bytes(scratch.as_mut_slice(), true)? {
                return Err(BamIoError::Format("truncated BAM record body".to_string()));
            }
            if !self.filter.matches_raw_record(scratch) {
                continue;
            }
            return BamRecordView::parse(scratch.as_slice()).map(Some);
        }
    }

    /// Zero-copy visitor loop over all records passing [`FilterSpec`], borrowing directly from
    /// decompressed BGZF blocks without copying contiguous records.
    pub fn for_each_filtered<F>(&mut self, mut callback: F) -> Result<(), BamIoError>
    where
        F: FnMut(BamRecordView<'_>) -> Result<(), BamIoError>,
    {
        if self.header.first_record_vpos.is_none() && self.end_vpos == u64::MAX {
            return Ok(());
        }
        let mut scratch = Vec::new();
        while let Some(raw) = self.stream.next_record_slice(self.end_vpos, &mut scratch)? {
            if !self.filter.matches_raw_record(raw) {
                continue;
            }
            let view = BamRecordView::parse(raw)?;
            callback(view)?;
        }
        Ok(())
    }
}
