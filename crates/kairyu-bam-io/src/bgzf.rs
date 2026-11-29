//! Parallel `libdeflater` + `rayon` BGZF block scanner, decompressor, and compressor
//! with 28-byte EOF verification and optional [`AccountedBudgetPool`] bounding.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::Arc;

use kairyu_mem_budget::{AccountedBudgetPool, MemoryController, MemoryReservation};
use libdeflater::{CompressionLvl, Compressor, Crc, Decompressor};
use rayon::prelude::*;

use crate::BamIoError;

/// Maximum uncompressed or compressed BGZF block size in bytes (`64 KiB`).
pub const MAX_BGZF_BLOCK_SIZE: usize = 65_536;
/// Standard BGZF target uncompressed payload per block (`65,280` bytes).
pub const BGZF_BLOCK_TARGET: usize = 65_280;
/// Estimated in-flight bytes per BGZF block across compressed and uncompressed buffers.
const BYTES_PER_INFLIGHT_BLOCK: usize = 96 * 1024;

/// Standard 28-byte empty BGZF EOF marker required at the end of valid BGZF/BAM files.
pub const BGZF_EOF_MARKER: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Metadata describing one BGZF block in compressed and uncompressed coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BgzfBlockMeta {
    pub cstart: u64,
    pub clen: u32,
    pub ustart: u64,
    pub ulen: u32,
}

/// Inspect a single BGZF block starting at `slice[0..]`.
///
/// Returns:
/// - `Ok(Some((clen, ulen)))` if a full BGZF block is contained in `slice`.
/// - `Ok(None)` if `slice` needs more bytes to finish the block header or payload.
/// - `Err(...)` if the block fails BGZF header, `BC` subfield, or size validation.
#[inline]
pub fn parse_bgzf_block_header(slice: &[u8]) -> Result<Option<(usize, usize)>, BamIoError> {
    if slice.len() < 18 {
        return Ok(None);
    }
    if slice[0] != 0x1f || slice[1] != 0x8b || slice[2] != 0x08 || (slice[3] & 0x04) == 0 {
        return Err(BamIoError::Format(format!(
            "invalid BGZF magic: {:02x} {:02x} {:02x} {:02x}",
            slice[0], slice[1], slice[2], slice[3]
        )));
    }
    let xlen = u16::from_le_bytes([slice[10], slice[11]]) as usize;
    let extra_end = 12 + xlen;
    if slice.len() < extra_end {
        return Ok(None);
    }

    let bsize: usize = if xlen == 6
        && slice[12] == b'B'
        && slice[13] == b'C'
        && slice[14] == 2
        && slice[15] == 0
    {
        (u16::from_le_bytes([slice[16], slice[17]]) as usize) + 1
    } else {
        let mut found = None;
        let mut p = 12usize;
        while p + 4 <= extra_end {
            let si1 = slice[p];
            let si2 = slice[p + 1];
            let slen = u16::from_le_bytes([slice[p + 2], slice[p + 3]]) as usize;
            if p + 4 + slen > extra_end {
                return Err(BamIoError::Format(
                    "truncated BGZF extra subfield".to_string(),
                ));
            }
            if si1 == b'B' && si2 == b'C' && slen == 2 {
                found = Some((u16::from_le_bytes([slice[p + 4], slice[p + 5]]) as usize) + 1);
                break;
            }
            p += 4 + slen;
        }
        found.ok_or_else(|| BamIoError::Format("missing BGZF BC extra subfield".to_string()))?
    };

    if bsize < extra_end + 8 || !(26..=MAX_BGZF_BLOCK_SIZE).contains(&bsize) {
        return Err(BamIoError::Format(format!("invalid BGZF BSIZE {bsize}")));
    }
    if slice.len() < bsize {
        return Ok(None);
    }

    let isize_val = u32::from_le_bytes([
        slice[bsize - 4],
        slice[bsize - 3],
        slice[bsize - 2],
        slice[bsize - 1],
    ]) as usize;
    if isize_val > MAX_BGZF_BLOCK_SIZE {
        return Err(BamIoError::Format(format!(
            "invalid BGZF ISIZE {isize_val}"
        )));
    }
    Ok(Some((bsize, isize_val)))
}

/// Scan all BGZF block headers in `data` without decompressing payloads.
///
/// Verifies that the buffer ends cleanly on a BGZF block boundary and includes a
/// valid 28-byte trailing empty EOF marker block (which is excluded from the
/// returned metadata vector).
pub fn scan_bgzf_blocks(data: &[u8]) -> Result<Vec<BgzfBlockMeta>, BamIoError> {
    if data.len() < BGZF_EOF_MARKER.len() {
        return Err(BamIoError::Format(
            "BGZF input shorter than 28-byte EOF marker".to_string(),
        ));
    }
    let mut blocks = Vec::new();
    let mut cpos = 0usize;
    let mut upos = 0u64;

    while cpos < data.len() {
        let Some((clen, ulen)) = parse_bgzf_block_header(&data[cpos..])? else {
            return Err(BamIoError::Format(format!(
                "truncated BGZF block at compressed offset {cpos}"
            )));
        };
        blocks.push(BgzfBlockMeta {
            cstart: cpos as u64,
            clen: clen as u32,
            ustart: upos,
            ulen: ulen as u32,
        });
        cpos += clen;
        upos += ulen as u64;
    }

    let Some(last) = blocks.pop() else {
        return Err(BamIoError::Format("empty BGZF input".to_string()));
    };
    let tail = &data[last.cstart as usize..last.cstart as usize + last.clen as usize];
    if last.ulen != 0 || tail != BGZF_EOF_MARKER {
        return Err(BamIoError::Format(
            "missing valid 28-byte BGZF EOF marker".to_string(),
        ));
    }
    Ok(blocks)
}

/// Verify that a seekable stream ends with the exact 28-byte [`BGZF_EOF_MARKER`].
pub fn verify_bgzf_eof<R: Read + Seek>(reader: &mut R) -> Result<bool, BamIoError> {
    let saved = reader
        .stream_position()
        .map_err(|e| BamIoError::Io(format!("stream_position failed: {e}")))?;
    let file_len = reader
        .seek(SeekFrom::End(0))
        .map_err(|e| BamIoError::Io(format!("seek to EOF failed: {e}")))?;
    if file_len < BGZF_EOF_MARKER.len() as u64 {
        let _ = reader.seek(SeekFrom::Start(saved));
        return Ok(false);
    }
    reader
        .seek(SeekFrom::End(-(BGZF_EOF_MARKER.len() as i64)))
        .map_err(|e| BamIoError::Io(format!("seek to EOF marker failed: {e}")))?;
    let mut tail = [0u8; 28];
    reader
        .read_exact(&mut tail)
        .map_err(|e| BamIoError::Io(format!("reading EOF marker failed: {e}")))?;
    reader
        .seek(SeekFrom::Start(saved))
        .map_err(|e| BamIoError::Io(format!("restore stream position failed: {e}")))?;
    Ok(tail == BGZF_EOF_MARKER)
}

/// Verify that a local BGZF/BAM file ends with the exact 28-byte [`BGZF_EOF_MARKER`].
pub fn verify_bgzf_eof_path(path: &Path) -> Result<bool, BamIoError> {
    let mut f = File::open(path)
        .map_err(|e| BamIoError::Io(format!("failed to open {}: {e}", path.display())))?;
    verify_bgzf_eof(&mut f)
}

/// Create a `libdeflater::Compressor` at the requested level (`1..=12`, defaults to level 6).
pub fn new_bgzf_compressor(level: i32) -> Compressor {
    let lvl = CompressionLvl::new(level).unwrap_or_else(|_| CompressionLvl::default());
    Compressor::new(lvl)
}

/// Compress a single BGZF block (`raw.len() <= BGZF_BLOCK_TARGET`) and append it to `out`.
pub fn compress_single_bgzf_block(
    comp: &mut Compressor,
    raw: &[u8],
    deflate_scratch: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> Result<(), BamIoError> {
    if raw.len() > BGZF_BLOCK_TARGET {
        return Err(BamIoError::Format(format!(
            "BGZF input block too large: {} > {}",
            raw.len(),
            BGZF_BLOCK_TARGET
        )));
    }
    if raw.is_empty() {
        out.extend_from_slice(&BGZF_EOF_MARKER);
        return Ok(());
    }

    let max_bound = comp.deflate_compress_bound(raw.len()).max(64);
    if deflate_scratch.len() < max_bound {
        deflate_scratch.resize(max_bound, 0);
    }
    let cdata_len = comp
        .deflate_compress(raw, deflate_scratch.as_mut_slice())
        .map_err(|e| BamIoError::Io(format!("BGZF deflate error: {e:?}")))?;

    let bsize = 18usize + cdata_len + 8usize;
    if bsize > MAX_BGZF_BLOCK_SIZE {
        return Err(BamIoError::Format(format!(
            "BGZF compressed block exceeds 65536 bytes: {bsize}"
        )));
    }

    let mut crc = Crc::new();
    crc.update(raw);
    let crc32 = crc.sum();
    let isize_val = raw.len() as u32;
    let bsize_m1 = (bsize - 1) as u16;

    let hdr: [u8; 18] = [
        0x1f,
        0x8b,
        0x08,
        0x04,
        0x00,
        0x00,
        0x00,
        0x00,
        0x00,
        0xff,
        0x06,
        0x00,
        b'B',
        b'C',
        0x02,
        0x00,
        (bsize_m1 & 0xFF) as u8,
        (bsize_m1 >> 8) as u8,
    ];
    out.reserve(bsize);
    out.extend_from_slice(&hdr);
    out.extend_from_slice(&deflate_scratch[..cdata_len]);
    out.extend_from_slice(&crc32.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(())
}

/// Compress arbitrary bytes into one or more valid BGZF blocks (without appending EOF marker).
pub fn compress_bgzf_bytes(
    comp: &mut Compressor,
    raw: &[u8],
    out: &mut Vec<u8>,
) -> Result<(), BamIoError> {
    if raw.is_empty() {
        return Ok(());
    }
    let mut scratch = Vec::new();
    for chunk in raw.chunks(BGZF_BLOCK_TARGET) {
        compress_single_bgzf_block(comp, chunk, &mut scratch, out)?;
    }
    Ok(())
}

/// Decompress a single BGZF block into `out`, verifying CRC32 and ISIZE via `libdeflater`.
#[inline]
pub fn decompress_bgzf_block(
    decomp: &mut Decompressor,
    comp: &[u8],
    isize_hint: usize,
    out: &mut Vec<u8>,
) -> Result<usize, BamIoError> {
    if isize_hint == 0 {
        let mut dummy = [0u8; 8];
        let actual = decomp
            .gzip_decompress(comp, &mut dummy)
            .map_err(|e| BamIoError::Format(format!("BGZF inflate error: {e:?}")))?;
        out.clear();
        if actual > 0 {
            out.extend_from_slice(&dummy[..actual]);
        }
        return Ok(actual);
    }
    let cap = isize_hint.max(MAX_BGZF_BLOCK_SIZE);
    if out.len() < cap {
        out.resize(cap, 0);
    }
    let actual = decomp
        .gzip_decompress(comp, &mut out[..cap])
        .map_err(|e| BamIoError::Format(format!("BGZF inflate error: {e:?}")))?;
    out.truncate(actual);
    Ok(actual)
}

struct RawBlockSlice {
    coff: u64,
    comp_start: usize,
    comp_end: usize,
    isize_hint: usize,
}

struct DecompBlock {
    coff: u64,
    data: Vec<u8>,
}

fn read_exact_or_eof<R: Read>(file: &mut R, buf: &mut [u8]) -> Result<usize, BamIoError> {
    let mut total = 0usize;
    while total < buf.len() {
        match file.read(&mut buf[total..]) {
            Ok(0) => return Ok(total),
            Ok(k) => total += k,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(BamIoError::Io(format!("read error: {e}"))),
        }
    }
    Ok(total)
}

fn read_raw_bgzf_block<R: Read>(
    file: &mut R,
    file_pos: &mut u64,
    comp_buf: &mut Vec<u8>,
) -> Result<Option<RawBlockSlice>, BamIoError> {
    let coff = *file_pos;
    let mut hdr = [0u8; 18];
    let n = read_exact_or_eof(file, &mut hdr)?;
    if n == 0 {
        return Ok(None);
    }
    if n < 18 {
        return Err(BamIoError::Format(format!(
            "truncated BGZF block header at offset {coff}"
        )));
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
        return Err(BamIoError::Format(format!(
            "invalid BGZF magic at offset {coff}: {:02x} {:02x} {:02x} {:02x}",
            hdr[0], hdr[1], hdr[2], hdr[3]
        )));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let comp_start = comp_buf.len();
    comp_buf.extend_from_slice(&hdr);

    let bsize: usize;
    let already_read: usize;
    if xlen == 6 && hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
        bsize = (u16::from_le_bytes([hdr[16], hdr[17]]) as usize) + 1;
        already_read = 18;
    } else {
        let extra_end = 12 + xlen;
        if extra_end > 18 {
            let need = extra_end - 18;
            let cur = comp_buf.len();
            comp_buf.resize(cur + need, 0);
            file.read_exact(&mut comp_buf[cur..cur + need])
                .map_err(|e| BamIoError::Io(format!("failed reading BGZF extra header: {e}")))?;
            already_read = extra_end;
        } else {
            already_read = 18;
        }
        let mut found_bsize = None;
        let mut p = 12usize;
        let extra_slice = &comp_buf[comp_start..comp_start + extra_end];
        while p + 4 <= extra_end {
            let si1 = extra_slice[p];
            let si2 = extra_slice[p + 1];
            let slen = u16::from_le_bytes([extra_slice[p + 2], extra_slice[p + 3]]) as usize;
            if si1 == b'B' && si2 == b'C' && slen == 2 && p + 6 <= extra_end {
                found_bsize = Some(
                    (u16::from_le_bytes([extra_slice[p + 4], extra_slice[p + 5]]) as usize) + 1,
                );
                break;
            }
            p += 4 + slen;
        }
        bsize = found_bsize
            .ok_or_else(|| BamIoError::Format(format!("missing BGZF BC subfield at offset {coff}")))?;
    }

    if bsize < already_read || !(26..=MAX_BGZF_BLOCK_SIZE).contains(&bsize) {
        return Err(BamIoError::Format(format!(
            "invalid BGZF BSIZE {bsize} at offset {coff}"
        )));
    }
    let rem = bsize - already_read;
    let cur = comp_buf.len();
    comp_buf.resize(cur + rem, 0);
    file.read_exact(&mut comp_buf[cur..cur + rem]).map_err(|e| {
        BamIoError::Io(format!(
            "failed reading BGZF block payload at offset {coff}: {e}"
        ))
    })?;

    let comp_end = comp_start + bsize;
    let isize_hint = u32::from_le_bytes([
        comp_buf[comp_end - 4],
        comp_buf[comp_end - 3],
        comp_buf[comp_end - 2],
        comp_buf[comp_end - 1],
    ]) as usize;

    *file_pos += bsize as u64;
    Ok(Some(RawBlockSlice {
        coff,
        comp_start,
        comp_end,
        isize_hint,
    }))
}

/// Parallel `libdeflater` + `rayon` BGZF reader with virtual-offset seeking and
/// optional [`AccountedBudgetPool`] bounding of in-flight block batches.
pub struct BgzfReader<R: Read + Seek> {
    inner: R,
    file_pos: u64,
    end_coff: u64,
    end_uoff: u16,
    bounded: bool,
    max_batch_blocks: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
    active_reservation: Option<MemoryReservation>,
    single_decomp: Decompressor,
    comp_buf: Vec<u8>,
    raw_meta: Vec<RawBlockSlice>,
    blocks: Vec<DecompBlock>,
    blk_idx: usize,
    uoff: usize,
    eof: bool,
}

impl<R: Read + Seek> BgzfReader<R> {
    /// Construct a BGZF reader starting at file offset 0.
    pub fn new(
        inner: R,
        batch_blocks: usize,
        pool: Option<Arc<rayon::ThreadPool>>,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, BamIoError> {
        Self::at_virtual_offset(inner, 0, None, batch_blocks, pool, budget_pool)
    }

    /// Construct a BGZF reader starting at a 64-bit virtual offset `(coff << 16) | uoff`
    /// with an optional exclusive end virtual offset `end_vpos`.
    pub fn at_virtual_offset(
        mut inner: R,
        start_vpos: u64,
        end_vpos: Option<u64>,
        batch_blocks: usize,
        pool: Option<Arc<rayon::ThreadPool>>,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Result<Self, BamIoError> {
        let start_coff = start_vpos >> 16;
        let start_uoff = (start_vpos & 0xFFFF) as u16;
        inner
            .seek(SeekFrom::Start(start_coff))
            .map_err(|e| BamIoError::Io(format!("BGZF seek to {start_coff} failed: {e}")))?;

        let (bounded, end_coff, end_uoff) = match end_vpos {
            Some(ev) => (true, ev >> 16, (ev & 0xFFFF) as u16),
            None => (false, u64::MAX, 0),
        };
        let eff_batch = if pool.is_some() {
            batch_blocks.max(1)
        } else {
            batch_blocks.clamp(1, 8)
        };

        let mut reader = Self {
            inner,
            file_pos: start_coff,
            end_coff,
            end_uoff,
            bounded,
            max_batch_blocks: eff_batch,
            pool,
            budget_pool,
            active_reservation: None,
            single_decomp: Decompressor::new(),
            comp_buf: Vec::new(),
            raw_meta: Vec::with_capacity(eff_batch),
            blocks: Vec::with_capacity(eff_batch),
            blk_idx: 0,
            uoff: 0,
            eof: false,
        };

        if start_uoff > 0 {
            reader.fetch_batch(true)?;
            if reader.blocks.is_empty() || (start_uoff as usize) > reader.blocks[0].data.len() {
                return Err(BamIoError::Format(format!(
                    "invalid BGZF virtual offset ({start_coff}, {start_uoff})"
                )));
            }
            reader.uoff = start_uoff as usize;
        }
        Ok(reader)
    }

    /// Seek to a new virtual offset range, dropping any currently buffered batch reservation.
    pub fn seek_virtual_offset(
        &mut self,
        start_vpos: u64,
        end_vpos: Option<u64>,
    ) -> Result<(), BamIoError> {
        let start_coff = start_vpos >> 16;
        let start_uoff = (start_vpos & 0xFFFF) as u16;
        self.inner
            .seek(SeekFrom::Start(start_coff))
            .map_err(|e| BamIoError::Io(format!("BGZF seek to {start_coff} failed: {e}")))?;

        let (bounded, end_coff, end_uoff) = match end_vpos {
            Some(ev) => (true, ev >> 16, (ev & 0xFFFF) as u16),
            None => (false, u64::MAX, 0),
        };
        self.file_pos = start_coff;
        self.end_coff = end_coff;
        self.end_uoff = end_uoff;
        self.bounded = bounded;
        self.blocks.clear();
        self.blk_idx = 0;
        self.uoff = 0;
        self.eof = false;
        self.active_reservation = None;

        if start_uoff > 0 {
            self.fetch_batch(true)?;
            if self.blocks.is_empty() || (start_uoff as usize) > self.blocks[0].data.len() {
                return Err(BamIoError::Format(format!(
                    "invalid BGZF virtual offset ({start_coff}, {start_uoff})"
                )));
            }
            self.uoff = start_uoff as usize;
        }
        Ok(())
    }

    /// Return bytes currently reserved in the attached [`AccountedBudgetPool`], if any.
    #[inline]
    pub fn active_reservation_bytes(&self) -> usize {
        self.active_reservation
            .as_ref()
            .map_or(0, MemoryReservation::bytes)
    }

    fn acquire_batch_budget(&mut self, desired_blocks: usize) -> Result<usize, BamIoError> {
        // Drop previous batch reservation first so its bytes are returned before reserving the next batch.
        self.active_reservation = None;
        let Some(ref pool) = self.budget_pool else {
            return Ok(desired_blocks);
        };

        let mut blocks = desired_blocks.max(1);
        loop {
            let need = blocks.saturating_mul(BYTES_PER_INFLIGHT_BLOCK);
            if let Some(res) = pool.try_reserve(need) {
                self.active_reservation = Some(res);
                return Ok(blocks);
            }
            if blocks <= 1 {
                return Err(BamIoError::BudgetExhausted {
                    requested_bytes: need,
                    limit_bytes: pool.limit_bytes(),
                });
            }
            blocks = (blocks / 2).max(1);
        }
    }

    fn fetch_batch(&mut self, allow_past_end: bool) -> Result<(), BamIoError> {
        self.comp_buf.clear();
        self.raw_meta.clear();
        self.blk_idx = 0;
        self.uoff = 0;

        let desired_n = if allow_past_end && self.bounded && self.file_pos > self.end_coff {
            1usize
        } else {
            self.max_batch_blocks
        };
        let target_n = self.acquire_batch_budget(desired_n)?;

        while self.raw_meta.len() < target_n {
            if !allow_past_end
                && self.bounded
                && (self.file_pos > self.end_coff
                    || (self.file_pos == self.end_coff && self.end_uoff == 0))
            {
                break;
            }
            match read_raw_bgzf_block(&mut self.inner, &mut self.file_pos, &mut self.comp_buf)? {
                Some(meta) => {
                    let is_empty_eof = meta.isize_hint == 0;
                    self.raw_meta.push(meta);
                    if is_empty_eof {
                        if self.raw_meta.len() == 1 {
                            continue;
                        }
                        break;
                    }
                }
                None => {
                    self.eof = true;
                    break;
                }
            }
        }

        let n_blocks = self.raw_meta.len();
        if n_blocks == 0 {
            self.blocks.clear();
            self.active_reservation = None;
            return Ok(());
        }

        while self.blocks.len() < n_blocks {
            self.blocks.push(DecompBlock {
                coff: 0,
                data: Vec::with_capacity(MAX_BGZF_BLOCK_SIZE),
            });
        }
        self.blocks.truncate(n_blocks);

        if let (Some(pool), true) = (self.pool.as_ref(), n_blocks > 1) {
            let comp_buf = &self.comp_buf;
            let raw_meta = &self.raw_meta;
            let blocks = &mut self.blocks;
            let res: Result<(), BamIoError> = pool.install(|| {
                blocks
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each_init(Decompressor::new, |decomp, (i, blk)| {
                        let meta = &raw_meta[i];
                        blk.coff = meta.coff;
                        decompress_bgzf_block(
                            decomp,
                            &comp_buf[meta.comp_start..meta.comp_end],
                            meta.isize_hint,
                            &mut blk.data,
                        )
                        .map(|_| ())
                    })
            });
            res?;
        } else {
            for (i, meta) in self.raw_meta.iter().enumerate() {
                let comp = &self.comp_buf[meta.comp_start..meta.comp_end];
                self.blocks[i].coff = meta.coff;
                let _ = decompress_bgzf_block(
                    &mut self.single_decomp,
                    comp,
                    meta.isize_hint,
                    &mut self.blocks[i].data,
                )?;
            }
        }

        // Tighten reservation to actual materialized bytes if smaller than worst-case estimate.
        if let Some(ref mut res) = self.active_reservation {
            let actual_bytes = self.comp_buf.len()
                + self
                    .blocks
                    .iter()
                    .map(|b| b.data.len())
                    .sum::<usize>();
            res.shrink_to(actual_bytes.max(1));
        }

        Ok(())
    }

    #[inline]
    pub(crate) fn advance_to_data(&mut self, allow_past_end: bool) -> Result<bool, BamIoError> {
        loop {
            while self.blk_idx < self.blocks.len()
                && self.uoff >= self.blocks[self.blk_idx].data.len()
            {
                self.blk_idx += 1;
                self.uoff = 0;
            }
            if self.blk_idx < self.blocks.len() {
                return Ok(true);
            }
            if self.eof {
                self.active_reservation = None;
                return Ok(false);
            }
            self.fetch_batch(allow_past_end)?;
            if self.blocks.is_empty() {
                return Ok(false);
            }
        }
    }

    /// Return the current virtual file offset `(coff << 16) | uoff`, or `None` at EOF.
    #[inline]
    pub fn current_vpos(&mut self) -> Result<Option<u64>, BamIoError> {
        if !self.advance_to_data(false)? {
            return Ok(None);
        }
        let blk = &self.blocks[self.blk_idx];
        Ok(Some((blk.coff << 16) | (self.uoff as u64)))
    }

    /// Fill `dst` with exact uncompressed bytes, returning `Ok(false)` only on clean EOF at byte 0.
    #[inline]
    pub fn read_exact_bytes(
        &mut self,
        dst: &mut [u8],
        allow_past_end: bool,
    ) -> Result<bool, BamIoError> {
        let mut filled = 0usize;
        while filled < dst.len() {
            if !self.advance_to_data(allow_past_end)? {
                if filled == 0 {
                    return Ok(false);
                }
                return Err(BamIoError::Format(
                    "unexpected EOF inside BGZF stream".to_string(),
                ));
            }
            let src = &self.blocks[self.blk_idx].data[self.uoff..];
            let take = src.len().min(dst.len() - filled);
            dst[filled..filled + take].copy_from_slice(&src[..take]);
            self.uoff += take;
            filled += take;
        }
        Ok(true)
    }

    /// Borrow the next raw BAM record body (excluding 4-byte `block_size`) directly from the
    /// decompressed BGZF block when contiguous, falling back to `scratch` only across block boundaries.
    #[inline]
    pub fn next_record_slice<'s>(
        &'s mut self,
        end_vpos: u64,
        scratch: &'s mut Vec<u8>,
    ) -> Result<Option<&'s [u8]>, BamIoError> {
        let Some(vpos) = self.current_vpos()? else {
            return Ok(None);
        };
        if vpos >= end_vpos {
            return Ok(None);
        }

        let can_borrow = {
            let blk_data = &self.blocks[self.blk_idx].data;
            let rem = blk_data.len() - self.uoff;
            if rem >= 4 {
                let bsz = u32::from_le_bytes([
                    blk_data[self.uoff],
                    blk_data[self.uoff + 1],
                    blk_data[self.uoff + 2],
                    blk_data[self.uoff + 3],
                ]) as usize;
                if rem >= 4 + bsz {
                    Some(bsz)
                } else {
                    None
                }
            } else {
                None
            }
        };

        if let Some(bsz) = can_borrow {
            let start = self.uoff + 4;
            let end = start + bsz;
            self.uoff = end;
            return Ok(Some(&self.blocks[self.blk_idx].data[start..end]));
        }

        let mut sz_bytes = [0u8; 4];
        if !self.read_exact_bytes(&mut sz_bytes, true)? {
            return Ok(None);
        }
        let bsz = u32::from_le_bytes(sz_bytes) as usize;
        scratch.resize(bsz, 0);
        if !self.read_exact_bytes(scratch.as_mut_slice(), true)? {
            return Err(BamIoError::Format("truncated BAM record body".to_string()));
        }
        Ok(Some(scratch.as_slice()))
    }
}

impl<R: Read + Seek> Read for BgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let has_data = self
            .advance_to_data(false)
            .map_err(|e| io::Error::other(e.to_string()))?;
        if !has_data {
            return Ok(0);
        }
        let src = &self.blocks[self.blk_idx].data[self.uoff..];
        let take = src.len().min(buf.len());
        buf[..take].copy_from_slice(&src[..take]);
        self.uoff += take;
        Ok(take)
    }
}

/// Parallel `libdeflater` + `rayon` BGZF writer with 28-byte EOF marker termination
/// and optional [`AccountedBudgetPool`] bounding of pending compression blocks.
pub struct BgzfWriter<W: Write> {
    writer: W,
    level: i32,
    max_batch_blocks: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
    budget_pool: Option<Arc<AccountedBudgetPool>>,
    cur_block: Vec<u8>,
    ready_blocks: Vec<Vec<u8>>,
    ready_reservations: Vec<MemoryReservation>,
    comp_blocks: Vec<Vec<u8>>,
    single_comp: Compressor,
    single_scratch: Vec<u8>,
    compressed_bytes_written: u64,
    finished: bool,
}

impl<W: Write> BgzfWriter<W> {
    /// Create a new BGZF writer with configurable compression level (`1..=12`), batch size,
    /// optional Rayon thread pool, and optional [`AccountedBudgetPool`].
    pub fn new(
        writer: W,
        compression_level: i32,
        batch_blocks: usize,
        pool: Option<Arc<rayon::ThreadPool>>,
        budget_pool: Option<Arc<AccountedBudgetPool>>,
    ) -> Self {
        let lvl = CompressionLvl::new(compression_level).unwrap_or_else(|_| CompressionLvl::default());
        let cap = batch_blocks.max(1);
        Self {
            writer,
            level: compression_level,
            max_batch_blocks: cap,
            pool,
            budget_pool,
            cur_block: Vec::with_capacity(BGZF_BLOCK_TARGET),
            ready_blocks: Vec::with_capacity(cap),
            ready_reservations: Vec::with_capacity(cap),
            comp_blocks: Vec::with_capacity(cap),
            single_comp: Compressor::new(lvl),
            single_scratch: Vec::new(),
            compressed_bytes_written: 0,
            finished: false,
        }
    }

    /// Return total compressed bytes written to the underlying writer so far.
    #[inline]
    pub fn compressed_bytes_written(&self) -> u64 {
        self.compressed_bytes_written
    }

    fn queue_current_block(&mut self) -> Result<(), BamIoError> {
        if self.cur_block.is_empty() {
            return Ok(());
        }
        let full = std::mem::replace(&mut self.cur_block, Vec::with_capacity(BGZF_BLOCK_TARGET));

        if let Some(pool) = self.budget_pool.clone() {
            let need = full.len().max(1);
            if let Some(res) = pool.try_reserve(need) {
                self.ready_reservations.push(res);
                self.ready_blocks.push(full);
            } else {
                // Flush queued blocks to reclaim budget, then retry once.
                self.flush_ready_blocks()?;
                if let Some(res) = pool.try_reserve(need) {
                    self.ready_reservations.push(res);
                    self.ready_blocks.push(full);
                } else {
                    // Stream single block directly without buffering if pool is smaller than one block.
                    let mut single_out = Vec::new();
                    compress_single_bgzf_block(
                        &mut self.single_comp,
                        &full,
                        &mut self.single_scratch,
                        &mut single_out,
                    )?;
                    self.writer
                        .write_all(&single_out)
                        .map_err(|e| BamIoError::Io(format!("BGZF write error: {e}")))?;
                    self.compressed_bytes_written += single_out.len() as u64;
                    return Ok(());
                }
            }
        } else {
            self.ready_blocks.push(full);
        }

        if self.ready_blocks.len() >= self.max_batch_blocks {
            self.flush_ready_blocks()?;
        }
        Ok(())
    }

    /// Compress and write all pending full blocks in order, releasing their budget reservations.
    pub fn flush_ready_blocks(&mut self) -> Result<(), BamIoError> {
        if self.ready_blocks.is_empty() {
            return Ok(());
        }
        let n = self.ready_blocks.len();
        while self.comp_blocks.len() < n {
            self.comp_blocks.push(Vec::new());
        }
        self.comp_blocks.truncate(n);

        if let (Some(pool), true) = (self.pool.as_ref(), n > 1) {
            let level = self.level;
            let ready = &self.ready_blocks;
            let comp_blocks = &mut self.comp_blocks;
            let res: Result<(), BamIoError> = pool.install(|| {
                comp_blocks
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each_init(
                        || {
                            let lvl = CompressionLvl::new(level)
                                .unwrap_or_else(|_| CompressionLvl::default());
                            (Compressor::new(lvl), Vec::new())
                        },
                        |(comp, scratch), (i, out)| {
                            out.clear();
                            compress_single_bgzf_block(comp, &ready[i], scratch, out)
                        },
                    )
            });
            res?;
        } else {
            for i in 0..n {
                self.comp_blocks[i].clear();
                compress_single_bgzf_block(
                    &mut self.single_comp,
                    &self.ready_blocks[i],
                    &mut self.single_scratch,
                    &mut self.comp_blocks[i],
                )?;
            }
        }

        for cb in &self.comp_blocks {
            self.writer
                .write_all(cb)
                .map_err(|e| BamIoError::Io(format!("BGZF write error: {e}")))?;
            self.compressed_bytes_written += cb.len() as u64;
        }

        self.ready_blocks.clear();
        self.ready_reservations.clear();
        Ok(())
    }

    /// Flush all buffered bytes, append the mandatory 28-byte [`BGZF_EOF_MARKER`],
    /// flush the underlying writer, and return it.
    pub fn finish(mut self) -> Result<W, BamIoError> {
        if !self.cur_block.is_empty() {
            self.queue_current_block()?;
        }
        self.flush_ready_blocks()?;
        self.writer
            .write_all(&BGZF_EOF_MARKER)
            .map_err(|e| BamIoError::Io(format!("BGZF EOF write error: {e}")))?;
        self.compressed_bytes_written += BGZF_EOF_MARKER.len() as u64;
        self.writer
            .flush()
            .map_err(|e| BamIoError::Io(format!("BGZF flush error: {e}")))?;
        self.finished = true;
        Ok(self.writer)
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let mut offset = 0usize;
        while offset < buf.len() {
            let space = BGZF_BLOCK_TARGET - self.cur_block.len();
            let take = space.min(buf.len() - offset);
            self.cur_block.extend_from_slice(&buf[offset..offset + take]);
            offset += take;
            if self.cur_block.len() == BGZF_BLOCK_TARGET {
                self.queue_current_block()
                    .map_err(|e| io::Error::other(e.to_string()))?;
            }
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.queue_current_block()
            .map_err(|e| io::Error::other(e.to_string()))?;
        self.flush_ready_blocks()
            .map_err(|e| io::Error::other(e.to_string()))?;
        self.writer.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build_rayon_pool;
    use std::io::Cursor;

    #[test]
    fn parallel_writer_and_reader_roundtrip_with_budget_pool() {
        let payload: Vec<u8> = (0..300_000usize).map(|i| ((i * 31 + 7) % 251) as u8).collect();
        let pool = build_rayon_pool(2).unwrap().map(Arc::new);
        let budget = Arc::new(AccountedBudgetPool::new(512 * 1024));

        let mut writer = BgzfWriter::new(Vec::new(), 4, 8, pool.clone(), Some(Arc::clone(&budget)));
        writer.write_all(&payload).unwrap();
        let compressed = writer.finish().unwrap();

        assert_eq!(budget.current_reserved_bytes(), 0);
        assert!(budget.peak_reserved_bytes() <= budget.limit_bytes());

        let blocks = scan_bgzf_blocks(&compressed).unwrap();
        assert!(blocks.len() >= 5);

        let mut cursor = Cursor::new(compressed);
        assert!(verify_bgzf_eof(&mut cursor).unwrap());

        let mut reader = BgzfReader::new(cursor, 16, pool, Some(Arc::clone(&budget))).unwrap();
        let mut recovered = Vec::new();
        reader.read_to_end(&mut recovered).unwrap();
        assert_eq!(recovered, payload);
        drop(reader);

        assert_eq!(budget.current_reserved_bytes(), 0);
        assert!(budget.peak_reserved_bytes() <= budget.limit_bytes());
    }

    #[test]
    fn budget_exhaustion_and_missing_eof_are_reported() {
        let mut writer = BgzfWriter::new(Vec::new(), 4, 2, None, None);
        writer.write_all(b"hello bgzf world").unwrap();
        let valid = writer.finish().unwrap();

        // Missing EOF marker fails verify_bgzf_eof and scan_bgzf_blocks.
        let truncated = valid[..valid.len() - 28].to_vec();
        let mut cur_bad = Cursor::new(truncated.clone());
        assert!(!verify_bgzf_eof(&mut cur_bad).unwrap());
        assert!(scan_bgzf_blocks(&truncated).is_err());

        // Pool smaller than one in-flight block reports BudgetExhausted cleanly.
        let tiny_pool = Arc::new(AccountedBudgetPool::new(1024));
        let mut reader = BgzfReader::new(Cursor::new(valid), 4, None, Some(Arc::clone(&tiny_pool))).unwrap();
        let mut out = Vec::new();
        let err = reader.read_to_end(&mut out).unwrap_err();
        assert!(err.to_string().contains("memory budget exhausted"));
        assert!(tiny_pool.rejection_count() >= 1);
        assert_eq!(tiny_pool.current_reserved_bytes(), 0);
    }
}
