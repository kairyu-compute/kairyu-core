//! SIMD `.fai`/`.gzi` FASTA indexing, zero-copy `memmap2` slicing, bounded-LRU
//! parallel BGZF random-access reading, and LUT IUPAC complement operations.
//!
//! BGZF cache capacities and worker pool sizes default automatically from
//! [`kairyu_mem_budget::detect_defaults`] and can also bind to a shared
//! [`kairyu_mem_budget::AccountedBudgetPool`].

pub mod bgzf;
pub mod complement;
pub mod fai;
pub mod reader;

use std::collections::HashMap;
use std::fmt;
use std::sync::{Arc, Mutex, OnceLock};

pub use bgzf::{
    build_bgzf_indices, decompress_bgzf_block, is_gzip_magic, parse_bgzf_block_at, read_gzi,
    scan_bgzf_blocks, validate_bgzf_header, write_gzi, BgzfBlockMeta, BgzfFastaReader, CacheStats,
    GziEntry, LruBlockCache, BGZF_MAX_BLOCK_SIZE,
};
pub use complement::{
    complement, complement_in_place, reverse_complement, reverse_complement_in_place,
    reverse_in_place, uppercase_in_place, ComplementError,
};
pub use fai::{
    build_fai, build_plain_fai, defline_from_chunk, format_fai, parse_fai_str, read_fai, write_fai,
    FaiRecord, FaiScanner,
};
pub use reader::{FetchManyIter, IndexedFasta, WindowSlice, WindowedIter};

/// Unified error type for `kairyu-faidx-io`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FaidxError {
    Io(String),
    Indexing(String),
    UnsupportedCompression(String),
    Fetch(String),
    InvalidBase(ComplementError),
}

impl fmt::Display for FaidxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FaidxError::Io(s) => write!(f, "FASTA I/O error: {s}"),
            FaidxError::Indexing(s) => write!(f, "FASTA index error: {s}"),
            FaidxError::UnsupportedCompression(s) => write!(f, "unsupported compression: {s}"),
            FaidxError::Fetch(s) => write!(f, "FASTA fetch error: {s}"),
            FaidxError::InvalidBase(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for FaidxError {}

impl From<ComplementError> for FaidxError {
    fn from(err: ComplementError) -> Self {
        FaidxError::InvalidBase(err)
    }
}

static BOUNDED_POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();

fn get_bounded_pool(num_threads: usize) -> Option<Arc<rayon::ThreadPool>> {
    let n = num_threads.clamp(2, 16);
    let map_lock = BOUNDED_POOLS.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = map_lock.lock().unwrap();
    if let Some(pool) = guard.get(&n) {
        return Some(Arc::clone(pool));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .stack_size(1024 * 1024)
        .thread_name(move |idx| format!("kairyu-faidx-{n}-{idx}"))
        .build()
        .ok()?;
    let arc = Arc::new(pool);
    guard.insert(n, Arc::clone(&arc));
    Some(arc)
}

/// Execute `op` using at most `max_threads` workers, capped dynamically by `work_items`.
/// Runs inline on the calling thread whenever `effective <= 1`.
pub(crate) fn run_bounded<F, R>(max_threads: usize, work_items: usize, op: F) -> R
where
    F: FnOnce() -> R + Send,
    R: Send,
{
    let effective = max_threads.min(work_items).min(16);
    if effective <= 1 {
        return op();
    }
    if let Some(pool) = get_bounded_pool(effective) {
        pool.install(op)
    } else {
        op()
    }
}
