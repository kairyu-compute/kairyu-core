//! Human-readable memory size parser (`512K`, `2G`, `4GiB`, `1.5G`, `1048576`).

use crate::{BudgetError, GIB, KIB, MIB, TIB};

/// Parse a human-readable memory size string into bytes.
///
/// Supports optional case-insensitive binary suffixes:
/// - `""` or `"B"`: bytes (`1`)
/// - `"K"`, `"KB"`, `"KiB"`: `1024` bytes
/// - `"M"`, `"MB"`, `"MiB"`: `1024^2` bytes
/// - `"G"`, `"GB"`, `"GiB"`: `1024^3` bytes
/// - `"T"`, `"TB"`, `"TiB"`: `1024^4` bytes
///
/// Rejects empty strings, zero or negative values, multiple decimal points,
/// unknown suffixes, and values exceeding `u64::MAX`.
pub fn parse_memory_size(raw: &str) -> Result<u64, BudgetError> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(BudgetError::InvalidSyntax("empty size string".to_string()));
    }

    let split_idx = s
        .find(|c: char| !(c.is_ascii_digit() || c == '.'))
        .unwrap_or(s.len());
    let (num_part, suffix_part) = s.split_at(split_idx);

    if num_part.is_empty() || num_part == "." {
        return Err(BudgetError::InvalidSyntax(format!(
            "missing numeric value in '{raw}'"
        )));
    }
    if num_part.bytes().filter(|&b| b == b'.').count() > 1 {
        return Err(BudgetError::InvalidSyntax(format!(
            "invalid numeric syntax in '{raw}'"
        )));
    }

    let suffix = suffix_part.trim().to_ascii_lowercase();
    let mult: u64 = match suffix.as_str() {
        "" | "b" => 1,
        "k" | "kb" | "kib" => KIB,
        "m" | "mb" | "mib" => MIB,
        "g" | "gb" | "gib" => GIB,
        "t" | "tb" | "tib" => TIB,
        _ => {
            return Err(BudgetError::InvalidSyntax(format!(
                "unknown memory unit '{suffix_part}' in '{raw}'"
            )))
        }
    };

    // Exact integer path avoids f64 precision loss for large integer byte counts.
    if !num_part.contains('.') {
        let integer: u64 = num_part.parse().map_err(|_| {
            BudgetError::Overflow(format!("integer value out of range in '{raw}'"))
        })?;
        if integer == 0 {
            return Err(BudgetError::InvalidSyntax(format!(
                "memory size must be positive in '{raw}'"
            )));
        }
        return integer
            .checked_mul(mult)
            .ok_or_else(|| BudgetError::Overflow(format!("byte count overflow in '{raw}'")));
    }

    let value: f64 = num_part
        .parse()
        .map_err(|_| BudgetError::InvalidSyntax(format!("cannot parse number in '{raw}'")))?;
    if !value.is_finite() || value <= 0.0 {
        return Err(BudgetError::InvalidSyntax(format!(
            "memory size must be positive in '{raw}'"
        )));
    }

    let bytes = (value * (mult as f64)).floor();
    if !bytes.is_finite() || bytes < 1.0 || bytes >= (u64::MAX as f64) {
        return Err(BudgetError::Overflow(format!(
            "byte count out of range in '{raw}'"
        )));
    }
    Ok(bytes as u64)
}

/// Parse a human-readable memory size string into `usize`.
pub fn parse_memory_size_usize(raw: &str) -> Result<usize, BudgetError> {
    let bytes = parse_memory_size(raw)?;
    usize::try_from(bytes)
        .map_err(|_| BudgetError::Overflow(format!("value exceeds platform usize in '{raw}'")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_integers_decimals_and_units() {
        assert_eq!(parse_memory_size("512K").unwrap(), 512 * KIB);
        assert_eq!(parse_memory_size("512kib").unwrap(), 512 * KIB);
        assert_eq!(parse_memory_size("2G").unwrap(), 2 * GIB);
        assert_eq!(parse_memory_size("4GiB").unwrap(), 4 * GIB);
        assert_eq!(parse_memory_size("1.5G").unwrap(), 1536 * MIB);
        assert_eq!(parse_memory_size("1.5 GB").unwrap(), 1536 * MIB);
        assert_eq!(parse_memory_size("256MiB").unwrap(), 256 * MIB);
        assert_eq!(parse_memory_size("1048576").unwrap(), MIB);
        assert_eq!(parse_memory_size("1024B").unwrap(), KIB);
        assert_eq!(parse_memory_size("0.5T").unwrap(), 512 * GIB);
        assert_eq!(parse_memory_size("  64m  ").unwrap(), 64 * MIB);
    }

    #[test]
    fn rejects_invalid_inputs() {
        assert!(parse_memory_size("").is_err());
        assert!(parse_memory_size("   ").is_err());
        assert!(parse_memory_size("0").is_err());
        assert!(parse_memory_size("0G").is_err());
        assert!(parse_memory_size("-4G").is_err());
        assert!(parse_memory_size("1.2.3G").is_err());
        assert!(parse_memory_size(".G").is_err());
        assert!(parse_memory_size("10PB").is_err());
        assert!(parse_memory_size("abc").is_err());
        assert!(parse_memory_size("99999999999999999999G").is_err());
    }
}
