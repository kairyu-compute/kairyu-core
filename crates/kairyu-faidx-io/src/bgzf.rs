//! Parallel `libdeflater` + `rayon` BGZF `.gzi` and `.fai` builder and RAM-aware
//! bounded `O(1)` LRU random-access BGZF FASTA reader automatically sized via
//! `kairyu-mem-budget`.

use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use kairyu_mem_budget::{
    detect_defaults, AccountedBudgetPool, MemoryController, MemoryReservation,
};
use libdeflater::Decompressor;
use memmap2::Mmap;
use rayon::prelude::*;

use crate::fai::{read_fai, write_fai, FaiRecord, FaiScanner};
use crate::{run_bounded, FaidxError};

pub const BGZF_MAX_BLOCK_SIZE: usize = 65_536;

/// Full BGZF block metadata obtained by scanning block headers without decompressing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BgzfBlockMeta {
    pub cstart: u64,
    pub clen: u32,
    pub ustart: u64,
    pub ulen: u32,
}

/// Compact `.gzi` index entry `(compressed_offset, uncompressed_offset)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GziEntry {
    pub cstart: u64,
    pub ustart: u64,
}

/// Diagnostic counters for the bounded LRU decompressed block cache.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CacheStats {
    pub max_bytes: usize,
    pub current_bytes: usize,
    pub cached_blocks: usize,
    pub hits: u64,
    pub misses: u64,
    pub evictions: u64,
}

/// Return true if `bytes` begins with the 2-byte gzip/BGZF magic (`0x1f, 0x8b`).
#[inline]
pub fn is_gzip_magic(bytes: &[u8]) -> bool {
    bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
}

/// Parse a single BGZF block header and ISIZE trailer at `cstart` within `data`.
/// Returns `(clen, ulen)`.
#[inline]
pub fn parse_bgzf_block_at(data: &[u8], cstart: usize) -> Result<(usize, usize), FaidxError> {
    let unsupported = || {
        FaidxError::UnsupportedCompression(
            "compressed FASTA must be BGZF (bgzip) format, not plain gzip".to_string(),
        )
    };

    if cstart + 18 > data.len() {
        return Err(unsupported());
    }
    let h = &data[cstart..];
    if h[0] != 0x1f || h[1] != 0x8b || h[2] != 0x08 || (h[3] & 0x04) == 0 {
        return Err(unsupported());
    }
    let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
    let extra_end = 12 + xlen;
    if cstart + extra_end + 8 > data.len() {
        return Err(unsupported());
    }

    let mut pos = 12usize;
    let mut bsize_opt: Option<usize> = None;
    while pos + 4 <= extra_end {
        let si1 = h[pos];
        let si2 = h[pos + 1];
        let slen = u16::from_le_bytes([h[pos + 2], h[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > extra_end {
            return Err(unsupported());
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            bsize_opt = Some(u16::from_le_bytes([h[pos], h[pos + 1]]) as usize);
            break;
        }
        pos += slen;
    }

    let bsize = bsize_opt.ok_or_else(unsupported)?;
    let clen = bsize + 1;
    if clen < extra_end + 8 || cstart + clen > data.len() {
        return Err(unsupported());
    }

    let isize_off = cstart + clen - 4;
    let ulen = u32::from_le_bytes([
        data[isize_off],
        data[isize_off + 1],
        data[isize_off + 2],
        data[isize_off + 3],
    ]) as usize;
    if ulen > BGZF_MAX_BLOCK_SIZE {
        return Err(unsupported());
    }

    Ok((clen, ulen))
}

/// Scan all BGZF blocks in `data` and validate the trailing empty EOF block.
pub fn scan_bgzf_blocks(data: &[u8], filename: &str) -> Result<Vec<BgzfBlockMeta>, FaidxError> {
    if data.is_empty() {
        return Err(FaidxError::UnsupportedCompression(
            "empty file is not valid BGZF".to_string(),
        ));
    }

    let mut blocks = Vec::new();
    let mut cpos: usize = 0;
    let mut upos: u64 = 0;

    while cpos < data.len() {
        let (clen, ulen) = parse_bgzf_block_at(data, cpos)?;
        blocks.push(BgzfBlockMeta {
            cstart: cpos as u64,
            clen: clen as u32,
            ustart: upos,
            ulen: ulen as u32,
        });
        cpos += clen;
        upos += ulen as u64;
    }

    let eof = blocks.pop().ok_or_else(|| {
        FaidxError::Io(format!(
            "BGZF EOF marker not found in {filename}"
        ))
    })?;
    if eof.ulen != 0 {
        return Err(FaidxError::Io(format!(
            "BGZF EOF marker not found in {filename}"
        )));
    }

    Ok(blocks)
}

/// Validate that `data` starts with a valid BGZF block header.
pub fn validate_bgzf_header(data: &[u8]) -> Result<(), FaidxError> {
    parse_bgzf_block_at(data, 0).map(|_| ())
}

/// Write an htslib/samtools-compatible `.gzi` binary index file.
/// Omits block 0 `(0, 0)` and empty intermediate blocks (`ulen == 0`).
pub fn write_gzi(gzi_path: &Path, blocks: &[BgzfBlockMeta]) -> Result<(), FaidxError> {
    let file = File::create(gzi_path).map_err(|e| {
        FaidxError::Io(format!("could not create .gzi {}: {e}", gzi_path.display()))
    })?;
    let mut writer = BufWriter::new(file);
    let non_empty_after_first: Vec<&BgzfBlockMeta> =
        blocks.iter().skip(1).filter(|b| b.ulen > 0).collect();
    let count = non_empty_after_first.len() as u64;
    writer
        .write_all(&count.to_le_bytes())
        .map_err(|e| FaidxError::Io(e.to_string()))?;
    for blk in non_empty_after_first {
        writer
            .write_all(&blk.cstart.to_le_bytes())
            .map_err(|e| FaidxError::Io(e.to_string()))?;
        writer
            .write_all(&blk.ustart.to_le_bytes())
            .map_err(|e| FaidxError::Io(e.to_string()))?;
    }
    writer.flush().map_err(|e| FaidxError::Io(e.to_string()))?;
    Ok(())
}

/// Read an htslib/samtools-compatible `.gzi` binary index file.
/// Always prepends block 0 `(cstart = 0, ustart = 0)`.
pub fn read_gzi(gzi_path: &Path) -> Result<Vec<GziEntry>, FaidxError> {
    let bytes = std::fs::read(gzi_path).map_err(|e| {
        FaidxError::Io(format!("could not read .gzi {}: {e}", gzi_path.display()))
    })?;
    if bytes.len() < 8 {
        return Err(FaidxError::Indexing(format!(
            "truncated .gzi file {}",
            gzi_path.display()
        )));
    }
    let count = u64::from_le_bytes(bytes[0..8].try_into().unwrap()) as usize;
    let expected_len = 8usize
        .checked_add(
            count
                .checked_mul(16)
                .ok_or_else(|| FaidxError::Indexing("corrupted .gzi count overflow".to_string()))?,
        )
        .ok_or_else(|| FaidxError::Indexing("corrupted .gzi size overflow".to_string()))?;
    if bytes.len() < expected_len {
        return Err(FaidxError::Indexing("truncated .gzi entries".to_string()));
    }

    let mut entries = Vec::with_capacity(count + 1);
    entries.push(GziEntry {
        cstart: 0,
        ustart: 0,
    });
    for i in 0..count {
        let base = 8 + i * 16;
        let cstart = u64::from_le_bytes(bytes[base..base + 8].try_into().unwrap());
        let ustart = u64::from_le_bytes(bytes[base + 8..base + 16].try_into().unwrap());
        entries.push(GziEntry { cstart, ustart });
    }
    Ok(entries)
}

/// Decompress a single BGZF block from `data` using a reusable `libdeflater::Decompressor`.
#[inline]
pub fn decompress_bgzf_block(
    decomp: &mut Decompressor,
    data: &[u8],
    cstart: usize,
    clen: usize,
    ulen: usize,
) -> Result<Vec<u8>, FaidxError> {
    let src = &data[cstart..cstart + clen];
    if ulen == 0 {
        let mut dummy = [0u8; 8];
        let written = decomp.gzip_decompress(src, &mut dummy).map_err(|e| {
            FaidxError::Io(format!("BGZF inflate failed at offset {cstart}: {e:?}"))
        })?;
        return Ok(dummy[..written].to_vec());
    }
    let mut out = vec![0u8; ulen];
    let written = decomp.gzip_decompress(src, &mut out).map_err(|e| {
        FaidxError::Io(format!("BGZF inflate failed at offset {cstart}: {e:?}"))
    })?;
    if written != ulen {
        return Err(FaidxError::Io(format!(
            "BGZF block uncompressed size mismatch at {cstart}: expected {ulen}, got {written}"
        )));
    }
    Ok(out)
}

/// Parallel `libdeflater` + bounded `rayon` BGZF `.fai` and `.gzi` builder.
///
/// Always builds `.fai` records if `fai_path` is `Some` OR if `build_fai_in_memory` is desired;
/// when `fai_path` is `Some(p)`, writes `.fai` to `p`. When `gzi_path` is `Some(p)`, writes `.gzi` to `p`.
pub fn build_bgzf_indices(
    fasta_path: &Path,
    fai_path: Option<&Path>,
    gzi_path: Option<&Path>,
    cache_bytes: usize,
    batch_blocks_override: Option<usize>,
    max_threads: usize,
) -> Result<(Option<Vec<FaiRecord>>, Vec<BgzfBlockMeta>), FaidxError> {
    build_bgzf_indices_internal(
        fasta_path,
        true,
        fai_path,
        gzi_path,
        cache_bytes,
        batch_blocks_override,
        max_threads,
    )
}

fn build_bgzf_indices_internal(
    fasta_path: &Path,
    need_fai_records: bool,
    fai_path: Option<&Path>,
    gzi_path: Option<&Path>,
    cache_bytes: usize,
    batch_blocks_override: Option<usize>,
    max_threads: usize,
) -> Result<(Option<Vec<FaiRecord>>, Vec<BgzfBlockMeta>), FaidxError> {
    let file = File::open(fasta_path).map_err(|e| {
        FaidxError::Io(format!("cannot open FASTA {}: {e}", fasta_path.display()))
    })?;
    let meta = file
        .metadata()
        .map_err(|e| FaidxError::Io(e.to_string()))?;
    if meta.len() == 0 {
        return Err(FaidxError::UnsupportedCompression(
            "empty file is not valid BGZF".to_string(),
        ));
    }

    // SAFETY: Read-only mmap of local BGZF file during indexing.
    let mmap = unsafe { Mmap::map(&file) }.map_err(|e| {
        FaidxError::Io(format!("failed to mmap {}: {e}", fasta_path.display()))
    })?;
    let blocks = scan_bgzf_blocks(&mmap, &fasta_path.display().to_string())?;

    let fai_records = if need_fai_records || fai_path.is_some() {
        let mut scanner = FaiScanner::new(fasta_path.display().to_string());
        let batch_blocks = batch_blocks_override
            .unwrap_or_else(|| (cache_bytes / BGZF_MAX_BLOCK_SIZE).clamp(4, 64))
            .clamp(4, 96);

        for batch in blocks.chunks(batch_blocks) {
            let decompressed: Result<Vec<Vec<u8>>, FaidxError> =
                if max_threads <= 1 || batch.len() <= 2 {
                    let mut decomp = Decompressor::new();
                    batch
                        .iter()
                        .map(|blk| {
                            decompress_bgzf_block(
                                &mut decomp,
                                &mmap,
                                blk.cstart as usize,
                                blk.clen as usize,
                                blk.ulen as usize,
                            )
                        })
                        .collect()
                } else {
                    run_bounded(max_threads, batch.len(), || {
                        batch
                            .par_iter()
                            .map_init(Decompressor::new, |decomp, blk| {
                                decompress_bgzf_block(
                                    decomp,
                                    &mmap,
                                    blk.cstart as usize,
                                    blk.clen as usize,
                                    blk.ulen as usize,
                                )
                            })
                            .collect()
                    })
                };

            for buf in decompressed? {
                if !buf.is_empty() {
                    scanner.feed_slice(&buf)?;
                }
            }
        }

        let records = scanner.finish()?;
        if let Some(out_fai) = fai_path {
            write_fai(out_fai, &records)?;
        }
        Some(records)
    } else {
        None
    };

    if let Some(out_gzi) = gzi_path {
        write_gzi(out_gzi, &blocks)?;
    }

    Ok((fai_records, blocks))
}

// ---------------------------------------------------------------------------
// Bounded-RAM O(1) LRU cache with optional AccountedBudgetPool reservations
// ---------------------------------------------------------------------------

struct LruNode {
    key: usize,
    data: Arc<Vec<u8>>,
    _reservation: Option<MemoryReservation>,
    prev: Option<usize>,
    next: Option<usize>,
}

/// Bounded-byte O(1) LRU cache for decompressed BGZF blocks.
///
/// When attached to an [`AccountedBudgetPool`], each cached block holds an RAII
/// [`MemoryReservation`] that is atomically released upon LRU eviction, cache
/// clear, or drop.
pub struct LruBlockCache {
    max_bytes: usize,
    current_bytes: usize,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
    map: HashMap<usize, usize>,
    nodes: Vec<Option<LruNode>>,
    free_list: Vec<usize>,
    head: Option<usize>,
    tail: Option<usize>,
    pub hits: u64,
    pub misses: u64,
    pub evictions: u64,
}

impl LruBlockCache {
    pub fn new(max_bytes: usize) -> Self {
        Self::with_budget_pool(max_bytes, None)
    }

    pub fn with_budget_pool(
        max_bytes: usize,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Self {
        let effective = max_bytes.max(BGZF_MAX_BLOCK_SIZE);
        Self {
            max_bytes: effective,
            current_bytes: 0,
            budget_pool,
            map: HashMap::new(),
            nodes: Vec::new(),
            free_list: Vec::new(),
            head: None,
            tail: None,
            hits: 0,
            misses: 0,
            evictions: 0,
        }
    }

    #[inline]
    pub fn max_bytes(&self) -> usize {
        self.max_bytes
    }

    #[inline]
    pub fn current_bytes(&self) -> usize {
        self.current_bytes
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.map.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    pub fn stats(&self) -> CacheStats {
        CacheStats {
            max_bytes: self.max_bytes,
            current_bytes: self.current_bytes,
            cached_blocks: self.map.len(),
            hits: self.hits,
            misses: self.misses,
            evictions: self.evictions,
        }
    }

    pub fn clear(&mut self) {
        self.map.clear();
        self.nodes.clear();
        self.free_list.clear();
        self.head = None;
        self.tail = None;
        self.current_bytes = 0;
    }

    pub fn set_max_bytes(&mut self, max_bytes: usize) {
        self.max_bytes = max_bytes.max(BGZF_MAX_BLOCK_SIZE);
        while self.current_bytes > self.max_bytes && self.tail.is_some() {
            self.evict_lru();
        }
    }

    #[inline]
    pub fn get(&mut self, key: usize) -> Option<Arc<Vec<u8>>> {
        if let Some(&node_idx) = self.map.get(&key) {
            self.hits += 1;
            self.move_to_front(node_idx);
            Some(Arc::clone(&self.nodes[node_idx].as_ref().unwrap().data))
        } else {
            self.misses += 1;
            None
        }
    }

    #[inline]
    pub fn peek(&self, key: usize) -> Option<Arc<Vec<u8>>> {
        self.map
            .get(&key)
            .and_then(|&idx| self.nodes[idx].as_ref().map(|n| Arc::clone(&n.data)))
    }

    pub fn insert(&mut self, key: usize, data: Arc<Vec<u8>>) {
        let data_len = data.len();
        if let Some(&existing_idx) = self.map.get(&key) {
            let old_len = self.nodes[existing_idx].as_ref().unwrap().data.len();
            if old_len == data_len {
                self.nodes[existing_idx].as_mut().unwrap().data = data;
                self.move_to_front(existing_idx);
                return;
            }
            // Drop old reservation and re-insert cleanly.
            self.remove_node(existing_idx);
        }

        while self.current_bytes + data_len > self.max_bytes && !self.map.is_empty() {
            self.evict_lru();
        }

        let reservation = if let Some(pool) = self.budget_pool.clone() {
            let mut acquired = pool.try_reserve(data_len);
            while acquired.is_none() && !self.map.is_empty() {
                self.evict_lru();
                acquired = pool.try_reserve(data_len);
            }
            if acquired.is_none() {
                // Skip caching if single block exceeds total available pool budget.
                return;
            }
            acquired
        } else {
            None
        };

        let node = LruNode {
            key,
            data,
            _reservation: reservation,
            prev: None,
            next: self.head,
        };

        let node_idx = if let Some(slot) = self.free_list.pop() {
            self.nodes[slot] = Some(node);
            slot
        } else {
            let slot = self.nodes.len();
            self.nodes.push(Some(node));
            slot
        };

        if let Some(old_head) = self.head {
            self.nodes[old_head].as_mut().unwrap().prev = Some(node_idx);
        } else {
            self.tail = Some(node_idx);
        }
        self.head = Some(node_idx);
        self.map.insert(key, node_idx);
        self.current_bytes += data_len;
    }

    fn remove_node(&mut self, node_idx: usize) {
        let Some(removed) = self.nodes[node_idx].take() else {
            return;
        };
        if let Some(p) = removed.prev {
            self.nodes[p].as_mut().unwrap().next = removed.next;
        } else {
            self.head = removed.next;
        }
        if let Some(nx) = removed.next {
            self.nodes[nx].as_mut().unwrap().prev = removed.prev;
        } else {
            self.tail = removed.prev;
        }
        self.map.remove(&removed.key);
        self.current_bytes = self.current_bytes.saturating_sub(removed.data.len());
        self.free_list.push(node_idx);
    }

    #[inline]
    fn move_to_front(&mut self, node_idx: usize) {
        if self.head == Some(node_idx) {
            return;
        }
        let (prev, next) = {
            let n = self.nodes[node_idx].as_ref().unwrap();
            (n.prev, n.next)
        };
        if let Some(p) = prev {
            self.nodes[p].as_mut().unwrap().next = next;
        }
        if let Some(nx) = next {
            self.nodes[nx].as_mut().unwrap().prev = prev;
        } else {
            self.tail = prev;
        }
        let old_head = self.head;
        if let Some(h) = old_head {
            self.nodes[h].as_mut().unwrap().prev = Some(node_idx);
        }
        {
            let n = self.nodes[node_idx].as_mut().unwrap();
            n.prev = None;
            n.next = old_head;
        }
        self.head = Some(node_idx);
        if self.tail.is_none() {
            self.tail = Some(node_idx);
        }
    }

    fn evict_lru(&mut self) {
        let Some(tail_idx) = self.tail else {
            return;
        };
        let evicted = self.nodes[tail_idx].take().unwrap();
        self.tail = evicted.prev;
        if let Some(new_tail) = self.tail {
            self.nodes[new_tail].as_mut().unwrap().next = None;
        } else {
            self.head = None;
        }
        self.map.remove(&evicted.key);
        self.current_bytes = self.current_bytes.saturating_sub(evicted.data.len());
        self.free_list.push(tail_idx);
        self.evictions += 1;
    }
}

thread_local! {
    static TLS_DECOMPRESSOR: RefCell<Decompressor> = RefCell::new(Decompressor::new());
}

/// RAM-aware bounded `O(1)` LRU random-access BGZF FASTA reader automatically
/// sized via [`kairyu_mem_budget::detect_defaults`] or an explicit budget pool.
pub struct BgzfFastaReader {
    mmap: Mmap,
    records: Vec<FaiRecord>,
    by_name: HashMap<String, usize>,
    entries: Vec<GziEntry>,
    cache: Mutex<LruBlockCache>,
    max_threads: usize,
}

fn companion_path(base: &Path, suffix: &str) -> PathBuf {
    let mut os = base.as_os_str().to_os_string();
    os.push(suffix);
    PathBuf::from(os)
}

impl BgzfFastaReader {
    /// Open a BGZF-compressed FASTA file, automatically sizing LRU cache and threads
    /// using [`kairyu_mem_budget::detect_defaults`].
    ///
    /// Loads existing `<path>.fai` and `<path>.gzi` if present; otherwise builds
    /// missing indices in memory without requiring write permissions.
    pub fn open(fasta_path: &Path) -> Result<Self, FaidxError> {
        Self::open_with_budget(fasta_path, None, None)
    }

    /// Open a BGZF FASTA file with an explicit byte budget and/or thread override.
    pub fn open_with_budget(
        fasta_path: &Path,
        budget_bytes: Option<u64>,
        max_threads: Option<usize>,
    ) -> Result<Self, FaidxError> {
        let defaults = detect_defaults(budget_bytes);
        let cache_bytes = defaults.cache_bytes;
        let threads = max_threads.unwrap_or(defaults.max_threads).clamp(1, 16);
        Self::open_configured(fasta_path, cache_bytes, threads, None)
    }

    /// Open a BGZF FASTA file whose LRU cache reserves bytes from a shared
    /// [`AccountedBudgetPool`].
    pub fn open_with_pool(
        fasta_path: &Path,
        pool: Arc<AccountedBudgetPool>,
        max_threads: Option<usize>,
    ) -> Result<Self, FaidxError> {
        let limit = pool.limit_bytes();
        let defaults = detect_defaults(Some(limit as u64));
        let cache_bytes = limit.min(defaults.cache_bytes.max(BGZF_MAX_BLOCK_SIZE));
        let threads = max_threads.unwrap_or(defaults.max_threads).clamp(1, 16);
        Self::open_configured(fasta_path, cache_bytes, threads, Some(pool))
    }

    /// Open a BGZF FASTA file with explicit pre-loaded `.fai` and `.gzi` metadata.
    pub fn from_parts(
        fasta_path: &Path,
        records: Vec<FaiRecord>,
        gzi_entries: Vec<GziEntry>,
        cache_bytes: usize,
        max_threads: usize,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, FaidxError> {
        let file = File::open(fasta_path).map_err(|e| {
            FaidxError::Io(format!("cannot open FASTA {}: {e}", fasta_path.display()))
        })?;
        let meta = file
            .metadata()
            .map_err(|e| FaidxError::Io(e.to_string()))?;
        if meta.len() == 0 {
            return Err(FaidxError::UnsupportedCompression(
                "empty file is not valid BGZF".to_string(),
            ));
        }
        // SAFETY: Read-only mapping of immutable local BGZF file.
        let mmap = unsafe { Mmap::map(&file) }.map_err(|e| {
            FaidxError::Io(format!("failed to mmap {}: {e}", fasta_path.display()))
        })?;
        validate_bgzf_header(&mmap)?;

        let mut by_name = HashMap::with_capacity(records.len());
        for (i, r) in records.iter().enumerate() {
            by_name.insert(r.name.clone(), i);
        }
        Ok(Self {
            mmap,
            records,
            by_name,
            entries: gzi_entries,
            cache: Mutex::new(LruBlockCache::with_budget_pool(cache_bytes, budget_pool)),
            max_threads: max_threads.clamp(1, 16),
        })
    }

    fn open_configured(
        fasta_path: &Path,
        cache_bytes: usize,
        max_threads: usize,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, FaidxError> {
        let fai_path = companion_path(fasta_path, ".fai");
        let gzi_path = companion_path(fasta_path, ".gzi");

        let loaded_fai = if fai_path.is_file() {
            Some(read_fai(&fai_path)?)
        } else {
            None
        };
        let loaded_gzi = if gzi_path.is_file() {
            Some(read_gzi(&gzi_path)?)
        } else {
            None
        };

        let (records, gzi_entries) = match (loaded_fai, loaded_gzi) {
            (Some(r), Some(g)) => (r, g),
            (maybe_r, maybe_g) => {
                let need_fai = maybe_r.is_none();
                let (built_fai, blocks) = build_bgzf_indices_internal(
                    fasta_path,
                    need_fai,
                    None,
                    None,
                    cache_bytes,
                    None,
                    max_threads,
                )?;
                let recs = maybe_r.or(built_fai).ok_or_else(|| {
                    FaidxError::Indexing("failed to build BGZF .fai records".to_string())
                })?;
                let gzi = match maybe_g {
                    Some(g) => g,
                    None => {
                        let mut entries = Vec::with_capacity(blocks.len().max(1));
                        entries.push(GziEntry {
                            cstart: 0,
                            ustart: 0,
                        });
                        for blk in blocks.iter().skip(1).filter(|b| b.ulen > 0) {
                            entries.push(GziEntry {
                                cstart: blk.cstart,
                                ustart: blk.ustart,
                            });
                        }
                        entries
                    }
                };
                (recs, gzi)
            }
        };

        Self::from_parts(
            fasta_path,
            records,
            gzi_entries,
            cache_bytes,
            max_threads,
            budget_pool,
        )
    }

    #[inline]
    pub fn records(&self) -> &[FaiRecord] {
        &self.records
    }

    #[inline]
    pub fn get_record(&self, name: &str) -> Option<&FaiRecord> {
        self.by_name.get(name).map(|&idx| &self.records[idx])
    }

    #[inline]
    pub fn num_blocks(&self) -> usize {
        self.entries.len()
    }

    #[inline]
    pub fn max_threads(&self) -> usize {
        self.max_threads
    }

    #[inline]
    pub fn cache_bytes(&self) -> usize {
        self.cache.lock().unwrap().max_bytes()
    }

    pub fn set_cache_bytes(&self, max_bytes: usize) {
        self.cache.lock().unwrap().set_max_bytes(max_bytes);
    }

    pub fn clear_cache(&self) {
        self.cache.lock().unwrap().clear();
    }

    pub fn cache_stats(&self) -> CacheStats {
        self.cache.lock().unwrap().stats()
    }

    #[inline]
    pub fn block_index_for_offset(&self, uoffset: u64) -> usize {
        let pos = self.entries.partition_point(|e| e.ustart <= uoffset);
        pos.saturating_sub(1)
    }

    #[inline]
    pub fn block_range(&self, u_start: u64, len: usize) -> (usize, usize) {
        if self.entries.is_empty() || len == 0 {
            return (0, 0);
        }
        let first = self.block_index_for_offset(u_start);
        let u_last = u_start.saturating_add(len as u64 - 1);
        let last = self.block_index_for_offset(u_last);
        (first, last)
    }

    /// Fetch or decompress-and-cache block `block_idx`.
    pub fn get_block(&self, block_idx: usize) -> Result<Arc<Vec<u8>>, FaidxError> {
        {
            let mut guard = self.cache.lock().unwrap();
            if let Some(hit) = guard.get(block_idx) {
                return Ok(hit);
            }
        }
        let cstart = self.entries[block_idx].cstart as usize;
        let (clen, ulen) = parse_bgzf_block_at(&self.mmap, cstart)?;
        let buf = if ulen == 0 {
            Vec::new()
        } else {
            TLS_DECOMPRESSOR.with(|cell| {
                let mut decomp = cell.borrow_mut();
                decompress_bgzf_block(&mut decomp, &self.mmap, cstart, clen, ulen)
            })?
        };
        let arc = Arc::new(buf);
        {
            let mut guard = self.cache.lock().unwrap();
            guard.insert(block_idx, Arc::clone(&arc));
        }
        Ok(arc)
    }

    /// Read `len` uncompressed bytes starting at uncompressed offset `u_start`, appending into `out`.
    pub fn read_uncompressed_into(
        &self,
        u_start: u64,
        len: usize,
        out: &mut Vec<u8>,
    ) -> Result<(), FaidxError> {
        if len == 0 || self.entries.is_empty() {
            return Ok(());
        }
        let mut blk_idx = self.block_index_for_offset(u_start);
        let mut within = (u_start - self.entries[blk_idx].ustart) as usize;
        let mut remaining = len;

        while remaining > 0 && blk_idx < self.entries.len() {
            let block = self.get_block(blk_idx)?;
            if block.is_empty() || within >= block.len() {
                blk_idx += 1;
                within = 0;
                continue;
            }
            let avail = block.len() - within;
            let take = avail.min(remaining);
            out.extend_from_slice(&block[within..within + take]);
            remaining -= take;
            blk_idx += 1;
            within = 0;
        }
        Ok(())
    }

    pub(crate) fn load_blocks_map(
        &self,
        block_indices: &[usize],
    ) -> Result<HashMap<usize, Arc<Vec<u8>>>, FaidxError> {
        let mut result = HashMap::with_capacity(block_indices.len());
        let mut missing = Vec::new();
        {
            let mut guard = self.cache.lock().unwrap();
            for &idx in block_indices {
                if idx >= self.entries.len() {
                    continue;
                }
                if let Some(hit) = guard.get(idx) {
                    result.insert(idx, hit);
                } else {
                    missing.push(idx);
                }
            }
        }
        if !missing.is_empty() {
            type BlockBatch = Vec<(usize, Arc<Vec<u8>>)>;
            let decompressed: Result<BlockBatch, FaidxError> =
                if self.max_threads <= 1 || missing.len() <= 2 {
                    TLS_DECOMPRESSOR.with(|cell| {
                        let mut decomp = cell.borrow_mut();
                        missing
                            .iter()
                            .map(|&idx| {
                                let cstart = self.entries[idx].cstart as usize;
                                let (clen, ulen) = parse_bgzf_block_at(&self.mmap, cstart)?;
                                let buf = if ulen == 0 {
                                    Vec::new()
                                } else {
                                    decompress_bgzf_block(&mut decomp, &self.mmap, cstart, clen, ulen)?
                                };
                                Ok((idx, Arc::new(buf)))
                            })
                            .collect()
                    })
                } else {
                    run_bounded(self.max_threads, missing.len(), || {
                        missing
                            .par_iter()
                            .map(|&idx| {
                                let cstart = self.entries[idx].cstart as usize;
                                let (clen, ulen) = parse_bgzf_block_at(&self.mmap, cstart)?;
                                let buf = if ulen == 0 {
                                    Vec::new()
                                } else {
                                    TLS_DECOMPRESSOR.with(|cell| {
                                        let mut decomp = cell.borrow_mut();
                                        decompress_bgzf_block(
                                            &mut decomp,
                                            &self.mmap,
                                            cstart,
                                            clen,
                                            ulen,
                                        )
                                    })?
                                };
                                Ok((idx, Arc::new(buf)))
                            })
                            .collect()
                    })
                };
            let items = decompressed?;
            let mut guard = self.cache.lock().unwrap();
            for (idx, arc) in items {
                guard.insert(idx, Arc::clone(&arc));
                result.insert(idx, arc);
            }
        }
        Ok(result)
    }

    pub(crate) fn read_uncompressed_from_map(
        &self,
        u_start: u64,
        len: usize,
        blocks: &HashMap<usize, Arc<Vec<u8>>>,
        out: &mut Vec<u8>,
    ) -> Result<(), FaidxError> {
        if len == 0 || self.entries.is_empty() {
            return Ok(());
        }
        let mut blk_idx = self.block_index_for_offset(u_start);
        let mut within = (u_start - self.entries[blk_idx].ustart) as usize;
        let mut remaining = len;

        while remaining > 0 && blk_idx < self.entries.len() {
            let block = match blocks.get(&blk_idx) {
                Some(b) => Arc::clone(b),
                None => self.get_block(blk_idx)?,
            };
            if block.is_empty() || within >= block.len() {
                blk_idx += 1;
                within = 0;
                continue;
            }
            let avail = block.len() - within;
            let take = avail.min(remaining);
            out.extend_from_slice(&block[within..within + take]);
            remaining -= take;
            blk_idx += 1;
            within = 0;
        }
        Ok(())
    }

    /// Fetch 0-based half-open slice `[start, end)` from contig `name`.
    pub fn fetch(&self, name: &str, start: u64, end: u64) -> Result<Vec<u8>, FaidxError> {
        let mut out = Vec::new();
        let mut scratch = Vec::new();
        self.fetch_into(name, start, end, &mut out, &mut scratch)?;
        Ok(out)
    }

    /// Fetch 1-based closed slice `[start_1based, end_1based]` (matching `samtools faidx`).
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

    /// Fetch 0-based half-open slice `[start, end)` into reusable `out` and `scratch` buffers.
    pub fn fetch_into(
        &self,
        name: &str,
        start: u64,
        end: u64,
        out: &mut Vec<u8>,
        scratch: &mut Vec<u8>,
    ) -> Result<(), FaidxError> {
        let rec = self
            .get_record(name)
            .ok_or_else(|| FaidxError::Fetch(format!("sequence '{name}' not found in index")))?;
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
        out.clear();
        if start == end || rec.rlen == 0 || rec.lenc == 0 {
            return Ok(());
        }
        out.reserve((end - start) as usize);
        let l0 = start / rec.lenc;
        let c0 = start % rec.lenc;
        let l1 = (end - 1) / rec.lenc;
        let c1 = (end - 1) % rec.lenc;
        let b_first = rec.offset + l0 * rec.lenb + c0;
        if l0 == l1 {
            self.read_uncompressed_into(b_first, (end - start) as usize, out)?;
        } else {
            let raw_len = ((l1 - l0) * rec.lenb + c1 + 1 - c0) as usize;
            scratch.clear();
            self.read_uncompressed_into(b_first, raw_len, scratch)?;
            strip_lines_from_raw_chunk(scratch, rec, start, end, out);
        }
        Ok(())
    }

    /// Batch-fetch 0-based half-open regions `[start, end)` in input order using
    /// cache-bounded BGZF block windows and parallel decompression.
    pub fn fetch_many<S: AsRef<str>>(
        &self,
        regions: &[(S, u64, u64)],
    ) -> Result<Vec<Vec<u8>>, FaidxError> {
        let n = regions.len();
        if n == 0 {
            return Ok(Vec::new());
        }

        struct Resolved {
            rec_idx: usize,
            start: u64,
            end: u64,
            b_first: u64,
            raw_len: usize,
            single_line: bool,
        }

        let mut resolved = Vec::with_capacity(n);
        for (name_ref, start, end) in regions {
            let name = name_ref.as_ref();
            let &rec_idx = self.by_name.get(name).ok_or_else(|| {
                FaidxError::Fetch(format!("sequence '{name}' not found in index"))
            })?;
            let rec = &self.records[rec_idx];
            if *end < *start || *end > rec.rlen {
                return Err(FaidxError::Fetch(format!(
                    "invalid range {name}:{start}-{end} (contig len {})",
                    rec.rlen
                )));
            }
            if *start == *end || rec.rlen == 0 || rec.lenc == 0 {
                resolved.push(Resolved {
                    rec_idx,
                    start: *start,
                    end: *end,
                    b_first: 0,
                    raw_len: 0,
                    single_line: true,
                });
            } else {
                let l0 = *start / rec.lenc;
                let c0 = *start % rec.lenc;
                let l1 = (*end - 1) / rec.lenc;
                let c1 = (*end - 1) % rec.lenc;
                let b_first = rec.offset + l0 * rec.lenb + c0;
                let raw_len = ((l1 - l0) * rec.lenb + c1 + 1 - c0) as usize;
                resolved.push(Resolved {
                    rec_idx,
                    start: *start,
                    end: *end,
                    b_first,
                    raw_len,
                    single_line: l0 == l1,
                });
            }
        }

        let mut results: Vec<Vec<u8>> = vec![Vec::new(); n];
        let mut nonempty: Vec<(usize, usize, usize)> = Vec::with_capacity(n);
        for (orig_idx, q) in resolved.iter().enumerate() {
            if q.raw_len > 0 {
                let (fb, lb) = self.block_range(q.b_first, q.raw_len);
                nonempty.push((fb, lb, orig_idx));
            }
        }
        if nonempty.is_empty() {
            return Ok(results);
        }

        nonempty.sort_unstable_by_key(|&(fb, lb, _)| (fb, lb));
        let max_blocks = (self.cache_bytes() / BGZF_MAX_BLOCK_SIZE).max(4);
        let mut cursor = 0usize;

        while cursor < nonempty.len() {
            let win_start = cursor;
            let mut unique_blocks: Vec<usize> = Vec::new();
            let mut seen: HashMap<usize, ()> = HashMap::new();

            while cursor < nonempty.len() {
                let (fb, lb, _) = nonempty[cursor];
                let needed_new = (fb..=lb).filter(|b| !seen.contains_key(b)).count();
                if !unique_blocks.is_empty() && unique_blocks.len() + needed_new > max_blocks {
                    break;
                }
                for b in fb..=lb {
                    if seen.insert(b, ()).is_none() {
                        unique_blocks.push(b);
                    }
                }
                cursor += 1;
            }

            let block_map = self.load_blocks_map(&unique_blocks)?;
            let window_slice = &nonempty[win_start..cursor];

            let extract_item = |&(_, _, orig_idx): &(usize, usize, usize)| -> Result<(usize, Vec<u8>), FaidxError> {
                let q = &resolved[orig_idx];
                let rec = &self.records[q.rec_idx];
                let mut out = Vec::with_capacity((q.end - q.start) as usize);
                if q.single_line {
                    self.read_uncompressed_from_map(q.b_first, q.raw_len, &block_map, &mut out)?;
                } else {
                    let mut raw = Vec::with_capacity(q.raw_len);
                    self.read_uncompressed_from_map(q.b_first, q.raw_len, &block_map, &mut raw)?;
                    strip_lines_from_raw_chunk(&raw, rec, q.start, q.end, &mut out);
                }
                Ok((orig_idx, out))
            };

            let extracted: Result<Vec<(usize, Vec<u8>)>, FaidxError> =
                if window_slice.len() >= 256 && self.max_threads > 1 {
                    run_bounded(self.max_threads, window_slice.len() / 128, || {
                        window_slice.par_iter().map(extract_item).collect()
                    })
                } else {
                    window_slice.iter().map(extract_item).collect()
                };

            for (orig_idx, seq) in extracted? {
                results[orig_idx] = seq;
            }
        }

        Ok(results)
    }
}

#[inline]
pub(crate) fn strip_lines_from_raw_chunk(
    raw: &[u8],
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

    let expected_raw_len = ((l1 - l0) * lenb + c1 + 1 - c0) as usize;
    if lenb >= lenc && raw.len() >= expected_raw_len {
        if l0 == l1 {
            out.extend_from_slice(&raw[..expected_raw_len]);
        } else {
            let first_len = (lenc - c0) as usize;
            out.extend_from_slice(&raw[..first_len]);
            let mut pos = (lenb - c0) as usize;
            let lenc_usize = lenc as usize;
            let lenb_usize = lenb as usize;
            for _ in (l0 + 1)..l1 {
                out.extend_from_slice(&raw[pos..pos + lenc_usize]);
                pos += lenb_usize;
            }
            let last_len = (c1 + 1) as usize;
            out.extend_from_slice(&raw[pos..pos + last_len]);
        }
    } else {
        for &b in raw {
            if b != b'\n' && b != b'\r' {
                out.push(b);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use libdeflater::{CompressionLvl, Compressor};

    fn make_bgzf_block(raw: &[u8]) -> Vec<u8> {
        let mut comp = Compressor::new(CompressionLvl::default());
        let mut gz = vec![0u8; comp.gzip_compress_bound(raw.len())];
        let written = comp.gzip_compress(raw, &mut gz).unwrap();
        gz.truncate(written);
        let tail = &gz[10..];
        let bsize = (12 + 6 + tail.len() - 1) as u16;
        let mut block = Vec::with_capacity(bsize as usize + 1);
        block.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 255]);
        block.extend_from_slice(&6u16.to_le_bytes());
        block.extend_from_slice(b"BC");
        block.extend_from_slice(&2u16.to_le_bytes());
        block.extend_from_slice(&bsize.to_le_bytes());
        block.extend_from_slice(tail);
        block
    }

    #[test]
    fn bgzf_reader_respects_accounted_budget_pool() {
        let dir = std::env::temp_dir().join(format!("kairyu_faidx_bgzf_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let fa_gz = dir.join("multi.fa.gz");
        let fai = dir.join("multi.fa.gz.fai");
        let gzi = dir.join("multi.fa.gz.gzi");

        let mut raw = Vec::new();
        raw.extend_from_slice(b">chr1\n");
        let mut full_seq = Vec::new();
        let alphabet = *b"ACGTNacgt";
        for line_i in 0..3200usize {
            let mut l = [0u8; 80];
            for (j, slot) in l.iter_mut().enumerate() {
                *slot = alphabet[(line_i * 7 + j * 3) % alphabet.len()];
            }
            raw.extend_from_slice(&l);
            raw.push(b'\n');
            full_seq.extend_from_slice(&l);
        }

        let mut bgzf = Vec::new();
        for chunk in raw.chunks(65_000) {
            bgzf.extend_from_slice(&make_bgzf_block(chunk));
        }
        bgzf.extend_from_slice(&make_bgzf_block(b""));
        std::fs::write(&fa_gz, &bgzf).unwrap();

        let (recs, _) =
            build_bgzf_indices(&fa_gz, Some(&fai), Some(&gzi), 256 * 1024, Some(8), 2).unwrap();
        assert_eq!(recs.unwrap()[0].rlen, (3200 * 80) as u64);

        let pool = Arc::new(AccountedBudgetPool::new(192 * 1024));
        let reader = BgzfFastaReader::open_with_pool(&fa_gz, Arc::clone(&pool), Some(2)).unwrap();

        let queries = vec![
            ("chr1", 200_000u64, 200_300u64),
            ("chr1", 0, 250),
            ("chr1", 64_950, 65_200),
            ("chr1", 129_980, 130_150),
        ];
        let got = reader.fetch_many(&queries).unwrap();
        for ((_, s, e), seq) in queries.iter().zip(got.iter()) {
            assert_eq!(seq.as_slice(), &full_seq[*s as usize..*e as usize]);
        }
        assert!(pool.peak_reserved_bytes() <= pool.limit_bytes());
        assert!(reader.cache_stats().evictions >= 1);

        drop(reader);
        assert_eq!(pool.current_reserved_bytes(), 0);

        // Plain non-BGZF gzip is rejected as UnsupportedCompression.
        let bad_gz = dir.join("plain_gzip.fa.gz");
        let mut comp = Compressor::new(CompressionLvl::default());
        let mut gz = vec![0u8; comp.gzip_compress_bound(32)];
        let w = comp.gzip_compress(b">chr1\nACGT\n", &mut gz).unwrap();
        gz.truncate(w);
        std::fs::write(&bad_gz, &gz).unwrap();
        let err = build_bgzf_indices(&bad_gz, None, None, 128 * 1024, None, 1).unwrap_err();
        assert!(matches!(err, FaidxError::UnsupportedCompression(_)));

        let _ = std::fs::remove_dir_all(&dir);
    }
}
