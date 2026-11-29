//! Zero-copy BAM record views, CIGAR/auxiliary tag iterators, boundary pre-filtering,
//! and optional ARM64 NEON 4-bit sequence decoding with exact scalar fallback.

#[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
use core::arch::aarch64::*;

use crate::BamIoError;

pub const BAM_FPAIRED: u16 = 0x0001;
pub const BAM_FPROPER_PAIR: u16 = 0x0002;
pub const BAM_FUNMAP: u16 = 0x0004;
pub const BAM_FMUNMAP: u16 = 0x0008;
pub const BAM_FREVERSE: u16 = 0x0010;
pub const BAM_FMREVERSE: u16 = 0x0020;
pub const BAM_FREAD1: u16 = 0x0040;
pub const BAM_FREAD2: u16 = 0x0080;
pub const BAM_FSECONDARY: u16 = 0x0100;
pub const BAM_FQCFAIL: u16 = 0x0200;
pub const BAM_FDUP: u16 = 0x0400;
pub const BAM_FSUPPLEMENTARY: u16 = 0x0800;

/// SAM/BAM 4-bit nucleotide lookup table.
pub const NT16_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

/// Single decoded BAM CIGAR operation (`(len << 4) | op`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CigarOp(pub u32);

impl CigarOp {
    /// Numeric SAM/BAM CIGAR operation code (`0..=8`: M,I,D,N,S,H,P,=,X).
    #[inline]
    pub const fn op(self) -> u8 {
        (self.0 & 0x0F) as u8
    }

    /// Operation length in bases.
    #[inline]
    pub const fn len(self) -> u32 {
        self.0 >> 4
    }

    /// True if operation length is zero.
    #[inline]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }

    /// Underlying packed `u32` word.
    #[inline]
    pub const fn raw(self) -> u32 {
        self.0
    }

    /// True for operations consuming reference bases (`M`, `D`, `N`, `=`, `X`).
    #[inline]
    pub const fn consumes_reference(self) -> bool {
        matches!(self.op(), 0 | 2 | 3 | 7 | 8)
    }

    /// True for operations consuming query bases (`M`, `I`, `S`, `=`, `X`).
    #[inline]
    pub const fn consumes_query(self) -> bool {
        matches!(self.op(), 0 | 1 | 4 | 7 | 8)
    }

    /// ASCII character representation of the CIGAR op (`MIDNSHP=X`).
    #[inline]
    pub const fn as_char(self) -> char {
        match self.op() {
            0 => 'M',
            1 => 'I',
            2 => 'D',
            3 => 'N',
            4 => 'S',
            5 => 'H',
            6 => 'P',
            7 => '=',
            8 => 'X',
            _ => '?',
        }
    }
}

/// Zero-allocation iterator over packed little-endian CIGAR words.
#[derive(Debug, Clone)]
pub struct CigarOpsIter<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> CigarOpsIter<'a> {
    #[inline]
    pub fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, pos: 0 }
    }
}

impl<'a> Iterator for CigarOpsIter<'a> {
    type Item = CigarOp;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.pos + 4 > self.bytes.len() {
            return None;
        }
        let w = u32::from_le_bytes([
            self.bytes[self.pos],
            self.bytes[self.pos + 1],
            self.bytes[self.pos + 2],
            self.bytes[self.pos + 3],
        ]);
        self.pos += 4;
        Some(CigarOp(w))
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let rem = (self.bytes.len().saturating_sub(self.pos)) / 4;
        (rem, Some(rem))
    }
}

impl<'a> ExactSizeIterator for CigarOpsIter<'a> {}

/// Typed zero-copy value for one BAM auxiliary tag.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AuxValue<'a> {
    Char(u8),
    Int(i64),
    Float(f32),
    Double(f64),
    Str(&'a [u8]),
    Hex(&'a [u8]),
    Array {
        subtype: u8,
        count: u32,
        bytes: &'a [u8],
    },
}

impl<'a> AuxValue<'a> {
    /// Return integer value if numeric (`c`, `C`, `s`, `S`, `i`, `I`).
    #[inline]
    pub fn as_int(&self) -> Option<i64> {
        match *self {
            AuxValue::Int(v) => Some(v),
            _ => None,
        }
    }

    /// Return NUL-stripped string slice if `Z` or `H`.
    #[inline]
    pub fn as_bytes(&self) -> Option<&'a [u8]> {
        match *self {
            AuxValue::Str(s) | AuxValue::Hex(s) => Some(s),
            _ => None,
        }
    }

    /// Return UTF-8 string slice if `Z` or `H` and valid UTF-8.
    #[inline]
    pub fn as_str(&self) -> Option<&'a str> {
        self.as_bytes().and_then(|b| std::str::from_utf8(b).ok())
    }

    /// Return floating-point value as `f64` if `f` or `d`.
    #[inline]
    pub fn as_float(&self) -> Option<f64> {
        match *self {
            AuxValue::Float(v) => Some(v as f64),
            AuxValue::Double(v) => Some(v),
            _ => None,
        }
    }
}

/// Raw auxiliary tag span borrowing directly from a BAM record's auxiliary byte tail.
#[derive(Debug, Clone, Copy)]
pub struct AuxTagSpan<'a> {
    pub tag: [u8; 2],
    pub val_type: u8,
    pub start: usize,
    pub end: usize,
    pub val_bytes: &'a [u8],
}

impl<'a> AuxTagSpan<'a> {
    /// Decode this span into a typed [`AuxValue`] without allocating.
    #[inline]
    pub fn value(&self) -> Option<AuxValue<'a>> {
        let vb = self.val_bytes;
        match self.val_type {
            b'A' => vb.first().copied().map(AuxValue::Char),
            b'c' => vb.first().map(|&b| AuxValue::Int((b as i8) as i64)),
            b'C' => vb.first().map(|&b| AuxValue::Int(b as i64)),
            b's' if vb.len() >= 2 => {
                Some(AuxValue::Int(i16::from_le_bytes([vb[0], vb[1]]) as i64))
            }
            b'S' if vb.len() >= 2 => {
                Some(AuxValue::Int(u16::from_le_bytes([vb[0], vb[1]]) as i64))
            }
            b'i' if vb.len() >= 4 => Some(AuxValue::Int(
                i32::from_le_bytes([vb[0], vb[1], vb[2], vb[3]]) as i64,
            )),
            b'I' if vb.len() >= 4 => Some(AuxValue::Int(
                u32::from_le_bytes([vb[0], vb[1], vb[2], vb[3]]) as i64,
            )),
            b'f' if vb.len() >= 4 => Some(AuxValue::Float(f32::from_le_bytes([
                vb[0], vb[1], vb[2], vb[3],
            ]))),
            b'd' if vb.len() >= 8 => Some(AuxValue::Double(f64::from_le_bytes([
                vb[0], vb[1], vb[2], vb[3], vb[4], vb[5], vb[6], vb[7],
            ]))),
            b'Z' => {
                let s = vb.strip_suffix(&[0]).unwrap_or(vb);
                Some(AuxValue::Str(s))
            }
            b'H' => {
                let s = vb.strip_suffix(&[0]).unwrap_or(vb);
                Some(AuxValue::Hex(s))
            }
            b'B' if vb.len() >= 5 => {
                let subtype = vb[0];
                let count = u32::from_le_bytes([vb[1], vb[2], vb[3], vb[4]]);
                Some(AuxValue::Array {
                    subtype,
                    count,
                    bytes: &vb[5..],
                })
            }
            _ => None,
        }
    }
}

/// Zero-allocation single-pass iterator over BAM auxiliary tags.
#[derive(Debug, Clone)]
pub struct AuxTagIter<'a> {
    aux: &'a [u8],
    pos: usize,
}

impl<'a> AuxTagIter<'a> {
    #[inline]
    pub fn new(aux: &'a [u8]) -> Self {
        Self { aux, pos: 0 }
    }
}

impl<'a> Iterator for AuxTagIter<'a> {
    type Item = AuxTagSpan<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        let n = self.aux.len();
        let start = self.pos;
        if start + 3 > n {
            self.pos = n;
            return None;
        }
        let tag = [self.aux[start], self.aux[start + 1]];
        let val_type = self.aux[start + 2];
        let val_start = start + 3;
        let end = match val_type {
            b'A' | b'c' | b'C' => {
                if val_start + 1 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 1
            }
            b's' | b'S' => {
                if val_start + 2 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 2
            }
            b'i' | b'I' | b'f' => {
                if val_start + 4 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 4
            }
            b'd' => {
                if val_start + 8 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 8
            }
            b'Z' | b'H' => match memchr::memchr(0, &self.aux[val_start..]) {
                Some(off) => val_start + off + 1,
                None => n,
            },
            b'B' => {
                if val_start + 5 > n {
                    self.pos = n;
                    return None;
                }
                let subtype = self.aux[val_start];
                let count = u32::from_le_bytes([
                    self.aux[val_start + 1],
                    self.aux[val_start + 2],
                    self.aux[val_start + 3],
                    self.aux[val_start + 4],
                ]) as usize;
                let elem_sz = match subtype {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => {
                        self.pos = n;
                        return None;
                    }
                };
                let byte_len = count.checked_mul(elem_sz)?;
                let total_end = val_start.checked_add(5)?.checked_add(byte_len)?;
                if total_end > n {
                    self.pos = n;
                    return None;
                }
                total_end
            }
            _ => {
                self.pos = n;
                return None;
            }
        };
        self.pos = end;
        Some(AuxTagSpan {
            tag,
            val_type,
            start,
            end,
            val_bytes: &self.aux[val_start..end],
        })
    }
}

/// Boundary pre-filter applied to BAM core header fields before materializing any
/// record fields, CIGAR arrays, sequences, or auxiliary tags.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FilterSpec {
    /// Every bit set here must be set in the alignment flag (`-f`).
    pub include_flags: u16,
    /// None of the bits set here may be set in the alignment flag (`-F`).
    pub exclude_flags: u16,
    /// Minimum mapping quality (`-q`).
    pub min_mapq: u8,
}

impl FilterSpec {
    /// Create a pass-through filter matching all records.
    #[inline]
    pub const fn new() -> Self {
        Self {
            include_flags: 0,
            exclude_flags: 0,
            min_mapq: 0,
        }
    }

    #[inline]
    pub const fn with_include_flags(mut self, flags: u16) -> Self {
        self.include_flags = flags;
        self
    }

    #[inline]
    pub const fn with_exclude_flags(mut self, flags: u16) -> Self {
        self.exclude_flags = flags;
        self
    }

    #[inline]
    pub const fn with_min_mapq(mut self, min_mapq: u8) -> Self {
        self.min_mapq = min_mapq;
        self
    }

    /// Evaluate filter directly on `(flag, mapq)` in O(1).
    #[inline(always)]
    pub const fn matches_header(&self, flag: u16, mapq: u8) -> bool {
        (flag & self.include_flags) == self.include_flags
            && (flag & self.exclude_flags) == 0
            && mapq >= self.min_mapq
    }

    /// Evaluate filter directly on a raw BAM record body slice (excluding 4-byte `block_size`)
    /// before parsing or materializing a [`BamRecordView`].
    #[inline(always)]
    pub fn matches_raw_record(&self, raw_body: &[u8]) -> bool {
        if raw_body.len() < 32 {
            return false;
        }
        let mapq = raw_body[9];
        let flag = u16::from_le_bytes([raw_body[14], raw_body[15]]);
        self.matches_header(flag, mapq)
    }

    /// Evaluate filter against a parsed [`BamRecordView`].
    #[inline(always)]
    pub fn matches(&self, view: &BamRecordView<'_>) -> bool {
        self.matches_header(view.flag(), view.mapq())
    }
}

/// Zero-copy view borrowing directly from a raw decompressed BAM record body
/// (bytes immediately following the 4-byte `block_size` prefix).
#[derive(Clone, Copy, Debug)]
pub struct BamRecordView<'a> {
    raw: &'a [u8],
    qname_end: usize,
    cigar_start: usize,
    cigar_end: usize,
    seq_start: usize,
    seq_end: usize,
    qual_end: usize,
}

impl<'a> BamRecordView<'a> {
    /// Validate fixed offsets and construct a zero-copy view over a raw BAM record body.
    #[inline]
    pub fn parse(raw: &'a [u8]) -> Result<Self, BamIoError> {
        if raw.len() < 32 {
            return Err(BamIoError::Format(format!(
                "truncated BAM record: {} bytes (< 32)",
                raw.len()
            )));
        }
        let l_read_name = raw[8] as usize;
        if l_read_name == 0 {
            return Err(BamIoError::Format(
                "invalid BAM record: l_read_name == 0".to_string(),
            ));
        }
        let n_cigar_op = u16::from_le_bytes([raw[12], raw[13]]) as usize;
        let l_seq_i32 = i32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
        if l_seq_i32 < 0 {
            return Err(BamIoError::Format(format!("negative BAM l_seq: {l_seq_i32}")));
        }
        let l_seq = l_seq_i32 as usize;

        let qname_end = 32usize.saturating_add(l_read_name);
        let cigar_start = qname_end;
        let cigar_end = cigar_start.saturating_add(n_cigar_op.saturating_mul(4));
        let seq_bytes_len = l_seq.div_ceil(2);
        let seq_start = cigar_end;
        let seq_end = seq_start.saturating_add(seq_bytes_len);
        let qual_end = seq_end.saturating_add(l_seq);
        if qual_end > raw.len() {
            return Err(BamIoError::Format(format!(
                "BAM record shorter than declared fields ({} < {qual_end})",
                raw.len()
            )));
        }

        Ok(Self {
            raw,
            qname_end,
            cigar_start,
            cigar_end,
            seq_start,
            seq_end,
            qual_end,
        })
    }

    /// Parse a record starting at the 4-byte `block_size` prefix (36-byte fixed header + body).
    /// Returns `(view, total_consumed_bytes)`.
    #[inline]
    pub fn parse_with_block_size(raw_with_prefix: &'a [u8]) -> Result<(Self, usize), BamIoError> {
        if raw_with_prefix.len() < 36 {
            return Err(BamIoError::Format(format!(
                "truncated BAM record prefix: {} bytes (< 36)",
                raw_with_prefix.len()
            )));
        }
        let bsz = u32::from_le_bytes([
            raw_with_prefix[0],
            raw_with_prefix[1],
            raw_with_prefix[2],
            raw_with_prefix[3],
        ]) as usize;
        let total = 4usize
            .checked_add(bsz)
            .ok_or_else(|| BamIoError::Format("BAM block_size overflow".to_string()))?;
        if total > raw_with_prefix.len() {
            return Err(BamIoError::Format(format!(
                "truncated BAM record: declared {bsz} bytes, only {} available",
                raw_with_prefix.len() - 4
            )));
        }
        let view = Self::parse(&raw_with_prefix[4..total])?;
        Ok((view, total))
    }

    /// Underlying raw BAM record body slice.
    #[inline]
    pub fn raw(&self) -> &'a [u8] {
        self.raw
    }

    /// 0-based reference sequence ID (`-1` if unmapped/unplaced).
    #[inline]
    pub fn ref_id(&self) -> i32 {
        i32::from_le_bytes([self.raw[0], self.raw[1], self.raw[2], self.raw[3]])
    }

    /// 0-based leftmost mapping position (`-1` if unplaced).
    #[inline]
    pub fn pos(&self) -> i32 {
        i32::from_le_bytes([self.raw[4], self.raw[5], self.raw[6], self.raw[7]])
    }

    /// Length of `read_name` including trailing NUL byte.
    #[inline]
    pub fn l_read_name(&self) -> u8 {
        self.raw[8]
    }

    /// Mapping quality (`0..=255`).
    #[inline]
    pub fn mapq(&self) -> u8 {
        self.raw[9]
    }

    /// Indexing bin stored in the BAM core.
    #[inline]
    pub fn bin(&self) -> u16 {
        u16::from_le_bytes([self.raw[10], self.raw[11]])
    }

    /// Number of CIGAR operations stored in the core CIGAR array.
    #[inline]
    pub fn n_cigar_op(&self) -> u16 {
        u16::from_le_bytes([self.raw[12], self.raw[13]])
    }

    /// Bitwise SAM alignment flag.
    #[inline]
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.raw[14], self.raw[15]])
    }

    /// Query sequence length in bases.
    #[inline]
    pub fn l_seq(&self) -> i32 {
        i32::from_le_bytes([self.raw[16], self.raw[17], self.raw[18], self.raw[19]])
    }

    /// Reference sequence ID of the mate / next segment (`-1` if unavailable).
    #[inline]
    pub fn next_ref_id(&self) -> i32 {
        i32::from_le_bytes([self.raw[20], self.raw[21], self.raw[22], self.raw[23]])
    }

    /// 0-based position of the mate / next segment (`-1` if unavailable).
    #[inline]
    pub fn next_pos(&self) -> i32 {
        i32::from_le_bytes([self.raw[24], self.raw[25], self.raw[26], self.raw[27]])
    }

    /// Observed template length (`TLEN`).
    #[inline]
    pub fn tlen(&self) -> i32 {
        i32::from_le_bytes([self.raw[28], self.raw[29], self.raw[30], self.raw[31]])
    }

    #[inline]
    pub fn is_paired(&self) -> bool {
        (self.flag() & BAM_FPAIRED) != 0
    }

    #[inline]
    pub fn is_proper_pair(&self) -> bool {
        (self.flag() & BAM_FPROPER_PAIR) != 0
    }

    #[inline]
    pub fn is_unmapped(&self) -> bool {
        (self.flag() & BAM_FUNMAP) != 0
    }

    #[inline]
    pub fn is_mate_unmapped(&self) -> bool {
        (self.flag() & BAM_FMUNMAP) != 0
    }

    #[inline]
    pub fn is_reverse(&self) -> bool {
        (self.flag() & BAM_FREVERSE) != 0
    }

    #[inline]
    pub fn is_secondary(&self) -> bool {
        (self.flag() & BAM_FSECONDARY) != 0
    }

    #[inline]
    pub fn is_qcfail(&self) -> bool {
        (self.flag() & BAM_FQCFAIL) != 0
    }

    #[inline]
    pub fn is_duplicate(&self) -> bool {
        (self.flag() & BAM_FDUP) != 0
    }

    #[inline]
    pub fn is_supplementary(&self) -> bool {
        (self.flag() & BAM_FSUPPLEMENTARY) != 0
    }

    #[inline]
    pub fn is_primary(&self) -> bool {
        (self.flag() & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) == 0
    }

    /// Zero-copy query read name slice without trailing NUL terminator.
    #[inline]
    pub fn read_name(&self) -> &'a [u8] {
        let raw_q = &self.raw[32..self.qname_end];
        match memchr::memchr(0, raw_q) {
            Some(z) => &raw_q[..z],
            None => raw_q,
        }
    }

    /// Raw little-endian core CIGAR bytes (`4 * n_cigar_op` bytes).
    #[inline]
    pub fn cigar_raw_bytes(&self) -> &'a [u8] {
        &self.raw[self.cigar_start..self.cigar_end]
    }

    /// Detect SAMv1 long-CIGAR placeholder (`<l_seq>S<rlen>N`) indicating real CIGAR is in `CG:B,I`.
    #[inline]
    pub fn needs_cg_cigar(&self) -> bool {
        if self.n_cigar_op() != 2 || self.l_seq() <= 0 {
            return false;
        }
        let cb = self.cigar_raw_bytes();
        let c0 = u32::from_le_bytes([cb[0], cb[1], cb[2], cb[3]]);
        let c1 = u32::from_le_bytes([cb[4], cb[5], cb[6], cb[7]]);
        (c0 & 0x0F) == 4 && (c0 >> 4) == (self.l_seq() as u32) && (c1 & 0x0F) == 3
    }

    /// Zero-allocation iterator over core CIGAR operations.
    #[inline]
    pub fn cigar_ops(&self) -> CigarOpsIter<'a> {
        CigarOpsIter::new(self.cigar_raw_bytes())
    }

    /// Zero-allocation iterator over effective CIGAR operations, automatically following
    /// the SAMv1 `CG:B,I` auxiliary tag when a long-CIGAR placeholder is present.
    #[inline]
    pub fn effective_cigar_ops(&self) -> CigarOpsIter<'a> {
        if self.needs_cg_cigar() {
            if let Some(AuxValue::Array {
                subtype: b'I',
                bytes,
                ..
            }) = self.aux_tag(*b"CG")
            {
                return CigarOpsIter::new(bytes);
            }
        }
        self.cigar_ops()
    }

    /// Exclusive 0-based reference end coordinate matching `htslib` `bam_endpos`.
    ///
    /// For mapped records, returns `pos + max(1, ref_span)`. For unmapped records with
    /// `pos >= 0`, returns `pos + 1`; for unplaced records (`pos < 0`), returns `pos`.
    /// Works directly for SAMv1 long-CIGAR placeholders because the `N` op stores exact `rlen`.
    #[inline]
    pub fn reference_end(&self) -> i32 {
        let pos = self.pos();
        if self.is_unmapped() {
            return if pos >= 0 { pos.saturating_add(1) } else { pos };
        }
        let rlen = cigar_ref_len(self.cigar_ops());
        pos.saturating_add(rlen.max(1))
    }

    /// 4-bit packed BAM sequence bytes (`(l_seq + 1) / 2` bytes).
    #[inline]
    pub fn seq_packed(&self) -> &'a [u8] {
        &self.raw[self.seq_start..self.seq_end]
    }

    /// Read a single ASCII base at 0-based query index `idx`.
    #[inline]
    pub fn seq_base(&self, idx: usize) -> u8 {
        seq_base_at(self.seq_packed(), idx)
    }

    /// Decode the full query sequence into `dst` (appending `l_seq` ASCII bytes).
    #[inline]
    pub fn decode_seq_into(&self, dst: &mut Vec<u8>) {
        decode_seq_slice_append(self.seq_packed(), 0, self.l_seq() as usize, dst);
    }

    /// Phred quality slice (raw BAM offsets without +33 ASCII shift).
    #[inline]
    pub fn qual(&self) -> &'a [u8] {
        &self.raw[self.seq_end..self.qual_end]
    }

    /// True if base qualities are present (first byte != `0xFF`).
    #[inline]
    pub fn has_qual(&self) -> bool {
        let q = self.qual();
        !q.is_empty() && q[0] != 0xFF
    }

    /// Raw trailing auxiliary data slice.
    #[inline]
    pub fn aux_bytes(&self) -> &'a [u8] {
        &self.raw[self.qual_end..]
    }

    /// Single-pass iterator over all auxiliary tags.
    #[inline]
    pub fn aux_iter(&self) -> AuxTagIter<'a> {
        AuxTagIter::new(self.aux_bytes())
    }

    /// Selective single-pass zero-allocation lookup for one 2-byte auxiliary tag
    /// (for example `*b"HP"`, `*b"PS"`, `*b"PC"`, `*b"NM"`, `*b"SA"`, `*b"RG"`).
    #[inline]
    pub fn aux_tag(&self, tag: [u8; 2]) -> Option<AuxValue<'a>> {
        for span in self.aux_iter() {
            if span.tag == tag {
                return span.value();
            }
        }
        None
    }
}

/// Contiguous slab of raw BAM record bodies (excluding 4-byte `block_size` prefixes).
#[derive(Debug, Default)]
pub struct RawRecordBatch {
    pub data: Vec<u8>,
    pub offsets: Vec<usize>,
}

impl RawRecordBatch {
    pub fn new() -> Self {
        Self {
            data: Vec::with_capacity(2 * 1024 * 1024),
            offsets: vec![0],
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
        self.offsets.clear();
        self.offsets.push(0);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn get(&self, idx: usize) -> &[u8] {
        &self.data[self.offsets[idx]..self.offsets[idx + 1]]
    }

    #[inline]
    pub fn push_slice(&mut self, body: &[u8]) {
        self.data.extend_from_slice(body);
        self.offsets.push(self.data.len());
    }
}

/// Reference span consumed by an iterator of [`CigarOp`]s (`M`, `D`, `N`, `=`, `X`).
#[inline]
pub fn cigar_ref_len<I: IntoIterator<Item = CigarOp>>(ops: I) -> i32 {
    let mut rlen = 0i32;
    for op in ops {
        if op.consumes_reference() {
            rlen = rlen.saturating_add(op.len() as i32);
        }
    }
    rlen
}

/// Read a single ASCII base from 4-bit packed BAM sequence at 0-based `query_idx`.
#[inline]
pub fn seq_base_at(packed: &[u8], query_idx: usize) -> u8 {
    let nib = (packed[query_idx >> 1] >> (((!query_idx) & 1) << 2)) & 0x0F;
    NT16_LUT[nib as usize]
}

/// Decode 4-bit packed BAM sequence slice `[start, end)` into `dst` (appending `end - start` bytes).
/// Uses ARM64 NEON table lookup (`vqtbl1q_u8`) when available and `disable-neon` is off,
/// with an identical scalar fallback.
#[inline]
pub fn decode_seq_slice_append(packed: &[u8], start: usize, end: usize, dst: &mut Vec<u8>) {
    if end <= start {
        return;
    }
    let slen = end - start;
    let base_len = dst.len();
    dst.resize(base_len + slen, 0);
    let out = &mut dst[base_len..];

    let mut k = start;
    let mut out_i = 0usize;

    #[cfg(all(target_arch = "aarch64", not(feature = "disable-neon")))]
    {
        if slen >= 32 {
            if (k & 1) != 0 {
                out[out_i] = NT16_LUT[(packed[k >> 1] & 0x0F) as usize];
                out_i += 1;
                k += 1;
            }
            // SAFETY: Loop condition `k + 32 <= end` guarantees 16 packed input bytes and
            // 32 output bytes are strictly within bounds of `packed` and `out`.
            unsafe {
                let lut = vld1q_u8(NT16_LUT.as_ptr());
                let mask_lo = vdupq_n_u8(0x0F);
                let p_ptr = packed.as_ptr();
                let o_ptr = out.as_mut_ptr();
                while k + 32 <= end {
                    let bytes = vld1q_u8(p_ptr.add(k >> 1));
                    let hi = vshrq_n_u8(bytes, 4);
                    let lo = vandq_u8(bytes, mask_lo);
                    let inter0 = vzip1q_u8(hi, lo);
                    let inter1 = vzip2q_u8(hi, lo);
                    vst1q_u8(o_ptr.add(out_i), vqtbl1q_u8(lut, inter0));
                    vst1q_u8(o_ptr.add(out_i + 16), vqtbl1q_u8(lut, inter1));
                    k += 32;
                    out_i += 32;
                }
            }
        }
    }

    while k < end {
        let nib = (packed[k >> 1] >> (((!k) & 1) << 2)) & 0x0F;
        out[out_i] = NT16_LUT[nib as usize];
        out_i += 1;
        k += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pack_seq(seq: &[u8]) -> Vec<u8> {
        let mut out = vec![0u8; seq.len().div_ceil(2)];
        for (i, &b) in seq.iter().enumerate() {
            let code = NT16_LUT.iter().position(|&x| x == b).unwrap_or(15) as u8;
            if (i & 1) == 0 {
                out[i >> 1] |= code << 4;
            } else {
                out[i >> 1] |= code;
            }
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn build_record(
        ref_id: i32,
        pos: i32,
        mapq: u8,
        flag: u16,
        next_ref_id: i32,
        next_pos: i32,
        tlen: i32,
        qname: &[u8],
        cigar: &[u32],
        seq: &[u8],
        qual: &[u8],
        aux: &[u8],
    ) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend_from_slice(&ref_id.to_le_bytes());
        body.extend_from_slice(&pos.to_le_bytes());
        body.push((qname.len() + 1) as u8);
        body.push(mapq);
        body.extend_from_slice(&4681u16.to_le_bytes());
        body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        body.extend_from_slice(&flag.to_le_bytes());
        body.extend_from_slice(&(seq.len() as i32).to_le_bytes());
        body.extend_from_slice(&next_ref_id.to_le_bytes());
        body.extend_from_slice(&next_pos.to_le_bytes());
        body.extend_from_slice(&tlen.to_le_bytes());
        body.extend_from_slice(qname);
        body.push(0);
        for &c in cigar {
            body.extend_from_slice(&c.to_le_bytes());
        }
        body.extend_from_slice(&pack_seq(seq));
        body.extend_from_slice(qual);
        body.extend_from_slice(aux);
        body
    }

    #[test]
    fn record_view_accessors_aux_tags_and_filter() {
        let mut aux = Vec::new();
        aux.extend_from_slice(b"RGZrg_alpha\0");
        aux.extend_from_slice(b"HPi");
        aux.extend_from_slice(&2i32.to_le_bytes());
        aux.extend_from_slice(b"PSi");
        aux.extend_from_slice(&9001i32.to_le_bytes());
        aux.extend_from_slice(b"PCc");
        aux.push(42u8);
        aux.extend_from_slice(b"NM");
        aux.push(b'C');
        aux.push(3u8);
        aux.extend_from_slice(b"SAZchr2,100,+,50M,60,0;\0");

        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let qual = vec![30u8; seq.len()];
        let cigar = [20 << 4, (5 << 4) | 2, 20 << 4];
        let raw = build_record(
            1,
            1000,
            60,
            BAM_FPAIRED | BAM_FPROPER_PAIR,
            1,
            1200,
            245,
            b"read_001",
            &cigar,
            seq,
            &qual,
            &aux,
        );

        let filter_pass = FilterSpec::new()
            .with_include_flags(BAM_FPAIRED)
            .with_exclude_flags(BAM_FUNMAP | BAM_FSECONDARY)
            .with_min_mapq(30);
        assert!(filter_pass.matches_raw_record(&raw));

        let filter_fail = FilterSpec::new().with_min_mapq(61);
        assert!(!filter_fail.matches_raw_record(&raw));

        let view = BamRecordView::parse(&raw).unwrap();
        assert_eq!(view.ref_id(), 1);
        assert_eq!(view.pos(), 1000);
        assert_eq!(view.l_read_name(), 9);
        assert_eq!(view.mapq(), 60);
        assert_eq!(view.n_cigar_op(), 3);
        assert_eq!(view.flag(), BAM_FPAIRED | BAM_FPROPER_PAIR);
        assert_eq!(view.l_seq(), 40);
        assert_eq!(view.next_ref_id(), 1);
        assert_eq!(view.next_pos(), 1200);
        assert_eq!(view.tlen(), 245);
        assert_eq!(view.read_name(), b"read_001");
        assert_eq!(view.reference_end(), 1045);

        let ops: Vec<char> = view.cigar_ops().map(CigarOp::as_char).collect();
        assert_eq!(ops, vec!['M', 'D', 'M']);

        assert_eq!(view.aux_tag(*b"HP"), Some(AuxValue::Int(2)));
        assert_eq!(view.aux_tag(*b"PS"), Some(AuxValue::Int(9001)));
        assert_eq!(view.aux_tag(*b"PC"), Some(AuxValue::Int(42)));
        assert_eq!(view.aux_tag(*b"NM"), Some(AuxValue::Int(3)));
        assert_eq!(
            view.aux_tag(*b"SA").and_then(|v| v.as_str()),
            Some("chr2,100,+,50M,60,0;")
        );
        assert_eq!(
            view.aux_tag(*b"RG").and_then(|v| v.as_str()),
            Some("rg_alpha")
        );
        assert_eq!(view.aux_tag(*b"ZZ"), None);

        let mut decoded = Vec::new();
        view.decode_seq_into(&mut decoded);
        assert_eq!(decoded, seq);
    }

    #[test]
    fn neon_and_scalar_seq_decode_match_all_substrings() {
        let seq = b"=ACMGRSVTWYHKDBNACGTACGTACGTACGTACGTACGTACGTACGTACGTNNNNACGT";
        let packed = pack_seq(seq);
        for start in 0..seq.len() {
            for end in start..=seq.len() {
                let mut got = Vec::new();
                decode_seq_slice_append(&packed, start, end, &mut got);
                assert_eq!(&got[..], &seq[start..end]);
            }
        }
    }

    #[test]
    fn long_cigar_cg_tag_resolves_effective_ops_and_reference_end() {
        let seq = b"ACGTACGTAC";
        let qual = vec![30u8; seq.len()];
        let placeholder = [((seq.len() as u32) << 4) | 4, (10u32 << 4) | 3];
        let real_cigar = [(5u32 << 4) | 7, (5u32 << 4) | 8];
        let mut aux = Vec::new();
        aux.extend_from_slice(b"CGBI");
        aux.extend_from_slice(&(real_cigar.len() as u32).to_le_bytes());
        for &c in &real_cigar {
            aux.extend_from_slice(&c.to_le_bytes());
        }
        let raw = build_record(0, 50, 60, 0, -1, -1, 0, b"long_read", &placeholder, seq, &qual, &aux);
        let view = BamRecordView::parse(&raw).unwrap();
        assert!(view.needs_cg_cigar());
        let ops: Vec<u32> = view.effective_cigar_ops().map(CigarOp::raw).collect();
        assert_eq!(ops, real_cigar);
        assert_eq!(view.reference_end(), 60);
    }
}
