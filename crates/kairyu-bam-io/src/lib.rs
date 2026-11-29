//! Pure-Rust parallel BGZF I/O, zero-copy BAM record views, boundary pre-filtering,
//! and native BAI index reading with zero `libhts` linkage.
//!
//! Integrates optionally with [`kairyu_mem_budget::AccountedBudgetPool`] to bound
//! in-flight BGZF decompression and compression block batches via RAII reservations.

pub mod bgzf;
pub mod header;
pub mod index;
pub mod record;
pub mod scan;

use std::fmt;

pub use bgzf::{
    compress_bgzf_bytes, compress_single_bgzf_block, decompress_bgzf_block, new_bgzf_compressor,
    parse_bgzf_block_header, scan_bgzf_blocks, verify_bgzf_eof, verify_bgzf_eof_path,
    BgzfBlockMeta, BgzfReader, BgzfWriter, BGZF_BLOCK_TARGET, BGZF_EOF_MARKER,
    MAX_BGZF_BLOCK_SIZE,
};
pub use header::{
    encode_bam_header_bytes, read_bam_header, read_bam_header_from_path, BamHeader, BamReference,
};
pub use index::{BaiIndex, BaiRefStats, IdxStats, IdxStatsRow, VirtualChunk, BAI_META_BIN};
pub use record::{
    cigar_ref_len, decode_seq_slice_append, seq_base_at, AuxTagIter, AuxTagSpan, AuxValue,
    BamRecordView, CigarOp, CigarOpsIter, FilterSpec, RawRecordBatch, BAM_FDUP, BAM_FMREVERSE,
    BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, NT16_LUT,
};
pub use scan::{
    count_bam_path, flagstat_bam_path, scan_bam_file, BamCoreHeader, BamCoreScanner,
    BamCoreVisitor, BamReader, Flagstat,
};

/// Unified error type for `kairyu-bam-io`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BamIoError {
    Io(String),
    Format(String),
    NotIndexed(String),
    BudgetExhausted { requested_bytes: usize, limit_bytes: usize },
}

impl fmt::Display for BamIoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BamIoError::Io(s) => write!(f, "BAM I/O error: {s}"),
            BamIoError::Format(s) => write!(f, "BAM format error: {s}"),
            BamIoError::NotIndexed(s) => write!(f, "BAM index error: {s}"),
            BamIoError::BudgetExhausted {
                requested_bytes,
                limit_bytes,
            } => write!(
                f,
                "memory budget exhausted requesting {requested_bytes} bytes (limit {limit_bytes} bytes)"
            ),
        }
    }
}

impl std::error::Error for BamIoError {}

/// Build an optional scoped Rayon thread pool for parallel BGZF processing.
///
/// - `threads == 1`: returns `Ok(None)` so execution stays strictly single-threaded.
/// - `threads == 0`: uses `available_parallelism().clamp(1, 8)`.
/// - `threads >= 2`: builds a bounded pool with `threads` worker threads.
pub fn build_rayon_pool(threads: usize) -> Result<Option<rayon::ThreadPool>, BamIoError> {
    let n = if threads == 0 {
        std::thread::available_parallelism()
            .map(|p| p.get())
            .unwrap_or(1)
            .clamp(1, 8)
    } else {
        threads
    };
    if n <= 1 {
        return Ok(None);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .stack_size(1024 * 1024)
        .thread_name(move |idx| format!("kairyu-bam-{n}-{idx}"))
        .build()
        .map_err(|e| BamIoError::Io(format!("failed to create rayon thread pool ({n}): {e}")))?;
    Ok(Some(pool))
}
