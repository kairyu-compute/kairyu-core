//! Fast 256-byte LUT IUPAC DNA complement and reverse-complement operations.

use std::fmt;

/// Lookup table mapping valid ASCII DNA/IUPAC bases to their complements while
/// preserving case. Invalid bytes map to `0`.
const COMPLEMENT_LUT: [u8; 256] = {
    let mut table = [0u8; 256];
    let src = b"ACTGNactgnYRWSKMDVHBXyrwskmdvhbx";
    let dst = b"TGACNtgacnRYWSMKHBDVXrywsmkhbdvx";
    let mut i = 0;
    while i < src.len() {
        table[src[i] as usize] = dst[i];
        i += 1;
    }
    table
};

/// Error reported when a non-IUPAC byte is encountered during complementation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ComplementError {
    pub bad_byte: u8,
    pub index: usize,
}

impl fmt::Display for ComplementError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "sequence contains non-DNA character '{}' at 1-based position {}",
            self.bad_byte as char,
            self.index + 1
        )
    }
}

impl std::error::Error for ComplementError {}

/// Complement ASCII DNA/IUPAC bytes in place, preserving case.
#[inline]
pub fn complement_in_place(buf: &mut [u8]) -> Result<(), ComplementError> {
    for (idx, b) in buf.iter_mut().enumerate() {
        let mapped = COMPLEMENT_LUT[*b as usize];
        if mapped == 0 {
            return Err(ComplementError {
                bad_byte: *b,
                index: idx,
            });
        }
        *b = mapped;
    }
    Ok(())
}

/// Return a complemented copy of `input`, preserving case.
#[inline]
pub fn complement(input: &[u8]) -> Result<Vec<u8>, ComplementError> {
    let mut out = vec![0u8; input.len()];
    for (idx, (&b, dst)) in input.iter().zip(out.iter_mut()).enumerate() {
        let mapped = COMPLEMENT_LUT[b as usize];
        if mapped == 0 {
            return Err(ComplementError {
                bad_byte: b,
                index: idx,
            });
        }
        *dst = mapped;
    }
    Ok(out)
}

/// Reverse-complement ASCII DNA/IUPAC bytes in place.
#[inline]
pub fn reverse_complement_in_place(buf: &mut [u8]) -> Result<(), ComplementError> {
    buf.reverse();
    complement_in_place(buf)
}

/// Return a reverse-complemented copy of `input` in a single allocation.
#[inline]
pub fn reverse_complement(input: &[u8]) -> Result<Vec<u8>, ComplementError> {
    let n = input.len();
    let mut out = vec![0u8; n];
    for (i, dst) in out.iter_mut().enumerate() {
        let b = input[n - 1 - i];
        let mapped = COMPLEMENT_LUT[b as usize];
        if mapped == 0 {
            return Err(ComplementError {
                bad_byte: b,
                index: i,
            });
        }
        *dst = mapped;
    }
    Ok(out)
}

/// Reverse a byte buffer in place.
#[inline]
pub fn reverse_in_place(buf: &mut [u8]) {
    buf.reverse();
}

/// Convert ASCII letters to uppercase in place.
#[inline]
pub fn uppercase_in_place(buf: &mut [u8]) {
    for b in buf.iter_mut() {
        b.make_ascii_uppercase();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_case_and_all_iupac_codes() {
        let src = b"ACTGNactgnYRWSKMDVHBXyrwskmdvhbx";
        let expected = b"TGACNtgacnRYWSMKHBDVXrywsmkhbdvx";
        assert_eq!(complement(src).unwrap(), expected);

        let rc = reverse_complement(src).unwrap();
        assert_eq!(reverse_complement(&rc).unwrap(), src);

        let mut in_place = src.to_vec();
        reverse_complement_in_place(&mut in_place).unwrap();
        assert_eq!(in_place, rc);
    }

    #[test]
    fn reports_invalid_dna_byte() {
        let err = complement(b"ACZGT").unwrap_err();
        assert_eq!(err.bad_byte, b'Z');
        assert_eq!(err.index, 2);
    }
}
