//! Memory-tier classification (`Tier8GiB`, `Tier16GiB`, `Tier32GiB`, `Tier64GiBPlus`)
//! and conservative runtime defaults (`cache_bytes`, `chunk_size`, `max_threads`,
//! `sort_per_thread_bytes`).

use crate::{detect_host_memory, parse_memory_size, BudgetError, BudgetMode, HostMemory, GIB, MIB};

/// Minimum single BGZF block buffer size (`64 KiB`).
pub const MIN_CACHE_BYTES: usize = 65_536;
/// Minimum derived cache floor when budget permits (`256 KiB`).
pub const MIN_POLICY_CACHE_BYTES: usize = 256 * 1024;
/// Minimum per-thread sort memory (`1 MiB`).
pub const MIN_SORT_PER_THREAD_BYTES: usize = 1 << 20;
/// Minimum total budget accepted by [`compute_sort_per_thread_bytes`] (`4 MiB`).
pub const MIN_BUDGET_BYTES: u64 = 4 << 20;

const BASE_SORT_OVERHEAD_BYTES: u64 = 24 << 20;
const PER_THREAD_BGZF_OVERHEAD_BYTES: u64 = 8 << 20;

/// Coarse physical or effective RAM tier used to select conservative runtime defaults.
#[repr(u32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MemoryTier {
    /// Up to 8 GiB total RAM (or <= 2 GiB available RAM).
    Tier8GiB = 0,
    /// Up to 16 GiB total RAM (or <= 6 GiB available RAM).
    Tier16GiB = 1,
    /// Up to 32 GiB total RAM (or <= 12 GiB available RAM).
    Tier32GiB = 2,
    /// Above 32 GiB total RAM with > 12 GiB available RAM.
    Tier64GiBPlus = 3,
}

impl MemoryTier {
    /// Classify a [`HostMemory`] reading plus optional explicit byte budget.
    pub fn classify(host: HostMemory, explicit_budget_bytes: Option<u64>) -> Self {
        let eff_total = match explicit_budget_bytes {
            Some(b) if b > 0 => b.min(host.total_bytes),
            _ => host.total_bytes,
        };
        let eff_avail = match explicit_budget_bytes {
            Some(b) if b > 0 => host.available_bytes.min(b),
            _ => host.available_bytes,
        };

        if eff_total <= 8 * GIB || eff_avail <= 2 * GIB {
            MemoryTier::Tier8GiB
        } else if eff_total <= 16 * GIB || eff_avail <= 6 * GIB {
            MemoryTier::Tier16GiB
        } else if eff_total <= 32 * GIB || eff_avail <= 12 * GIB {
            MemoryTier::Tier32GiB
        } else {
            MemoryTier::Tier64GiBPlus
        }
    }

    /// Return a stable lowercase tier label for logs and metrics.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            MemoryTier::Tier8GiB => "8GiB",
            MemoryTier::Tier16GiB => "16GiB",
            MemoryTier::Tier32GiB => "32GiB",
            MemoryTier::Tier64GiBPlus => "64GiB+",
        }
    }
}

/// Conservative resource defaults derived from host RAM, container limits, and
/// any explicit memory budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResourceDefaults {
    pub host: HostMemory,
    pub tier: MemoryTier,
    pub budget_mode: BudgetMode,
    pub effective_budget_bytes: u64,
    pub cache_bytes: usize,
    pub chunk_size: usize,
    pub bgzf_batch_blocks: usize,
    pub max_threads: usize,
    pub sort_per_thread_bytes: usize,
}

fn available_cpus() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(2)
        .max(1)
}

/// Compute safe per-thread sort memory from a total advisory process budget.
///
/// Accounts for:
/// 1. Fixed runtime, header, and merge-heap overhead (`24 MiB + 8 MiB * eff_threads`,
///    capped at 35% of `total_budget_bytes`).
/// 2. Record pointer arrays, sort scratch, and allocator fragmentation (`1.45x`
///    standard or `1.80x` for template-coordinate sorting).
/// 3. A hard floor of [`MIN_SORT_PER_THREAD_BYTES`] (`1 MiB`).
pub fn compute_sort_per_thread_bytes(
    total_budget_bytes: u64,
    n_threads: usize,
    is_template_coord: bool,
) -> Result<usize, BudgetError> {
    if total_budget_bytes < MIN_BUDGET_BYTES {
        return Err(BudgetError::TooSmall {
            parsed_bytes: total_budget_bytes,
            min_bytes: MIN_BUDGET_BYTES,
        });
    }

    let eff_threads = n_threads.max(1) as u64;
    let raw_fixed = BASE_SORT_OVERHEAD_BYTES
        .saturating_add(eff_threads.saturating_mul(PER_THREAD_BGZF_OVERHEAD_BYTES));
    let max_fixed = (total_budget_bytes.saturating_mul(35)) / 100;
    let fixed_overhead = raw_fixed.min(max_fixed);

    let after_fixed = total_budget_bytes.saturating_sub(fixed_overhead);
    let (num, den): (u64, u64) = if is_template_coord {
        (100, 180)
    } else {
        (100, 145)
    };
    let usable = (after_fixed.saturating_mul(num)) / den;
    let per_thread_u64 = (usable / eff_threads).max(MIN_SORT_PER_THREAD_BYTES as u64);
    Ok(usize::try_from(per_thread_u64).unwrap_or(usize::MAX / 2))
}

/// Pure function computing conservative [`ResourceDefaults`] from a [`HostMemory`]
/// snapshot, optional explicit byte budget, and logical CPU count.
pub fn compute_defaults(
    host: HostMemory,
    explicit_budget_bytes: Option<u64>,
    cpus: usize,
) -> ResourceDefaults {
    let cpus = cpus.max(1);
    let normalized_explicit = explicit_budget_bytes.filter(|&b| b > 0);
    let tier = MemoryTier::classify(host, normalized_explicit);

    let budget_mode = if host.cgroup_limit_bytes.is_some() {
        BudgetMode::Enforced
    } else {
        BudgetMode::Advisory
    };

    // Effective budget defaults to 50% of available RAM (floored at 64 MiB when possible)
    // unless the caller specified an explicit target.
    let auto_budget = (host.available_bytes / 2)
        .max((64 * MIB).min(host.total_bytes))
        .min(host.total_bytes);
    let effective_budget_bytes = match normalized_explicit {
        Some(b) => b.min(host.total_bytes.max(b)),
        None => auto_budget,
    };

    let (tier_cache_cap, chunk_size, base_batch_blocks, tier_thread_cap): (
        usize,
        usize,
        usize,
        usize,
    ) = match tier {
        MemoryTier::Tier8GiB => (4 * 1024 * 1024, 256, 16, 4),
        MemoryTier::Tier16GiB => (8 * 1024 * 1024, 512, 32, 6),
        MemoryTier::Tier32GiB => (16 * 1024 * 1024, 1024, 64, 8),
        MemoryTier::Tier64GiBPlus => (32 * 1024 * 1024, 2048, 96, 16),
    };

    let max_threads = match normalized_explicit {
        Some(b) if b <= 4 * MIB => cpus.min(2),
        Some(b) if b <= 128 * MIB => cpus.min(4),
        _ => cpus.min(tier_thread_cap),
    }
    .max(1);

    let cache_bytes = match normalized_explicit {
        Some(b) => {
            let b_usize = usize::try_from(b).unwrap_or(usize::MAX);
            if b_usize < MIN_POLICY_CACHE_BYTES {
                b_usize.max(MIN_CACHE_BYTES)
            } else {
                (b_usize / 4).clamp(MIN_POLICY_CACHE_BYTES, tier_cache_cap)
            }
        }
        None => {
            let eighth = usize::try_from(host.available_bytes / 8).unwrap_or(usize::MAX);
            eighth.clamp(MIN_POLICY_CACHE_BYTES, tier_cache_cap)
        }
    };

    let bgzf_batch_blocks = (cache_bytes / MIN_CACHE_BYTES).clamp(4, base_batch_blocks);

    let sort_budget = effective_budget_bytes.max(MIN_BUDGET_BYTES);
    let sort_per_thread_bytes =
        compute_sort_per_thread_bytes(sort_budget, max_threads, false)
            .unwrap_or(MIN_SORT_PER_THREAD_BYTES);

    ResourceDefaults {
        host,
        tier,
        budget_mode,
        effective_budget_bytes,
        cache_bytes,
        chunk_size,
        bgzf_batch_blocks,
        max_threads,
        sort_per_thread_bytes,
    }
}

/// Detect live host/cgroup RAM and CPU count and compute [`ResourceDefaults`].
pub fn detect_defaults(explicit_budget_bytes: Option<u64>) -> ResourceDefaults {
    compute_defaults(detect_host_memory(), explicit_budget_bytes, available_cpus())
}

/// Resolve an explicit byte budget with fallback to a named environment variable
/// (such as `KAIRYU_MEMORY_BUDGET`).
pub fn resolve_budget_from_env(
    explicit_budget_bytes: Option<u64>,
    env_var: &str,
) -> Result<Option<u64>, BudgetError> {
    if let Some(b) = explicit_budget_bytes {
        return Ok(Some(b));
    }
    if let Ok(raw) = std::env::var(env_var) {
        let trimmed = raw.trim();
        if !trimmed.is_empty() {
            return Ok(Some(parse_memory_size(trimmed)?));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_all_four_memory_tiers() {
        let h8 = HostMemory {
            total_bytes: 8 * GIB,
            available_bytes: 4 * GIB,
            cgroup_limit_bytes: None,
        };
        let d8 = compute_defaults(h8, None, 16);
        assert_eq!(d8.tier, MemoryTier::Tier8GiB);
        assert_eq!(d8.cache_bytes, 4 * 1024 * 1024);
        assert_eq!(d8.chunk_size, 256);
        assert_eq!(d8.max_threads, 4);

        let h16 = HostMemory {
            total_bytes: 16 * GIB,
            available_bytes: 10 * GIB,
            cgroup_limit_bytes: None,
        };
        let d16 = compute_defaults(h16, None, 16);
        assert_eq!(d16.tier, MemoryTier::Tier16GiB);
        assert_eq!(d16.cache_bytes, 8 * 1024 * 1024);
        assert_eq!(d16.chunk_size, 512);
        assert_eq!(d16.max_threads, 6);

        let h32 = HostMemory {
            total_bytes: 32 * GIB,
            available_bytes: 20 * GIB,
            cgroup_limit_bytes: None,
        };
        let d32 = compute_defaults(h32, None, 16);
        assert_eq!(d32.tier, MemoryTier::Tier32GiB);
        assert_eq!(d32.cache_bytes, 16 * 1024 * 1024);
        assert_eq!(d32.chunk_size, 1024);
        assert_eq!(d32.max_threads, 8);

        let h64 = HostMemory {
            total_bytes: 64 * GIB,
            available_bytes: 48 * GIB,
            cgroup_limit_bytes: None,
        };
        let d64 = compute_defaults(h64, None, 24);
        assert_eq!(d64.tier, MemoryTier::Tier64GiBPlus);
        assert_eq!(d64.cache_bytes, 32 * 1024 * 1024);
        assert_eq!(d64.chunk_size, 2048);
        assert_eq!(d64.max_threads, 16);
        assert!(d64.sort_per_thread_bytes > d32.sort_per_thread_bytes);
    }

    #[test]
    fn explicit_small_budget_tightens_defaults() {
        let h64 = HostMemory {
            total_bytes: 64 * GIB,
            available_bytes: 48 * GIB,
            cgroup_limit_bytes: None,
        };
        let d = compute_defaults(h64, Some(8 * MIB), 16);
        assert_eq!(d.tier, MemoryTier::Tier8GiB);
        assert_eq!(d.cache_bytes, 2 * 1024 * 1024);
        assert!(d.max_threads <= 4);

        let tiny = compute_defaults(h64, Some(2 * MIB), 16);
        assert_eq!(tiny.tier, MemoryTier::Tier8GiB);
        assert_eq!(tiny.cache_bytes, 512 * 1024);
        assert!(tiny.max_threads <= 2);
    }

    #[test]
    fn sort_per_thread_bytes_respects_overhead_and_floor() {
        assert!(compute_sort_per_thread_bytes(2 * MIB, 4, false).is_err());

        let std_bytes = compute_sort_per_thread_bytes(2 * GIB, 4, false).unwrap();
        let tmpl_bytes = compute_sort_per_thread_bytes(2 * GIB, 4, true).unwrap();
        assert!(std_bytes > tmpl_bytes);
        assert!(std_bytes * 4 < (2 * GIB) as usize);

        let floor_bytes = compute_sort_per_thread_bytes(4 * MIB, 8, false).unwrap();
        assert_eq!(floor_bytes, MIN_SORT_PER_THREAD_BYTES);
    }
}
