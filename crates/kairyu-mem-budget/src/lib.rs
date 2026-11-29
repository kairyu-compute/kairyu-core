//! Host and container RAM detection, memory-tier resource defaults, human size
//! parsing, and thread-safe RAII memory budget pools for Kairyu Core.
//!
//! This crate implements the `Core Memory` specification with three explicit
//! enforcement levels ([`BudgetMode::Advisory`], [`BudgetMode::Accounted`], and
//! [`BudgetMode::Enforced`]), atomic RAII reservations via [`MemoryReservation`],
//! and a C-ABI interface exported under the `ffi` feature (enabled by default).

pub mod host;
pub mod parse;
pub mod pool;
pub mod tier;

#[cfg(feature = "ffi")]
pub mod ffi;

use std::fmt;

pub const KIB: u64 = 1024;
pub const MIB: u64 = 1024 * KIB;
pub const GIB: u64 = 1024 * MIB;
pub const TIB: u64 = 1024 * GIB;

pub use host::{
    apply_cgroup_limits, detect_host_memory, detect_linux_memory_in, parse_cgroup_limit_text,
    parse_proc_meminfo, HostMemory,
};
pub use parse::{parse_memory_size, parse_memory_size_usize};
pub use pool::{AccountedBudgetPool, MemoryController, MemoryReservation, PoolStats};
pub use tier::{
    compute_defaults, compute_sort_per_thread_bytes, detect_defaults, resolve_budget_from_env,
    MemoryTier, ResourceDefaults, MIN_BUDGET_BYTES, MIN_SORT_PER_THREAD_BYTES,
};

/// Enforcement level governing a memory budget contract.
#[repr(u32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BudgetMode {
    /// Planner sizes caches, chunks, and worker counts to stay near target.
    /// Does not hard-cap external heaps or OS page cache.
    Advisory = 0,
    /// Participating buffers and caches acquire byte reservations from a shared
    /// [`AccountedBudgetPool`] before growing or spilling.
    Accounted = 1,
    /// Execution runs inside an external OS or container memory ceiling
    /// (such as Linux `cgroup v2 memory.max`).
    Enforced = 2,
}

impl BudgetMode {
    /// Return a stable lowercase identifier for logs and diagnostics.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            BudgetMode::Advisory => "advisory",
            BudgetMode::Accounted => "accounted",
            BudgetMode::Enforced => "enforced",
        }
    }

    /// Convert a raw C-ABI discriminant into a [`BudgetMode`].
    #[inline]
    pub const fn from_u32(raw: u32) -> Option<Self> {
        match raw {
            0 => Some(BudgetMode::Advisory),
            1 => Some(BudgetMode::Accounted),
            2 => Some(BudgetMode::Enforced),
            _ => None,
        }
    }
}

impl fmt::Display for BudgetMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Errors produced when parsing or validating memory budget values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BudgetError {
    InvalidSyntax(String),
    TooSmall { parsed_bytes: u64, min_bytes: u64 },
    Overflow(String),
}

impl fmt::Display for BudgetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BudgetError::InvalidSyntax(msg) => write!(f, "invalid memory size: {msg}"),
            BudgetError::TooSmall {
                parsed_bytes,
                min_bytes,
            } => write!(
                f,
                "memory budget {parsed_bytes} bytes is smaller than minimum {min_bytes} bytes"
            ),
            BudgetError::Overflow(msg) => write!(f, "memory size overflow: {msg}"),
        }
    }
}

impl std::error::Error for BudgetError {}
