//! C-ABI bindings for `kairyu-mem-budget` (`include/kairyu_mem_budget.h`).

use std::ffi::{c_char, CStr};

use crate::{
    compute_defaults, compute_sort_per_thread_bytes, detect_defaults, detect_host_memory,
    parse_memory_size, AccountedBudgetPool, BudgetError, BudgetMode, HostMemory,
    MemoryReservation, MemoryTier, ResourceDefaults,
};

pub const KAIRYU_MB_OK: i32 = 0;
pub const KAIRYU_MB_ERR_INVALID_ARG: i32 = -1;
pub const KAIRYU_MB_ERR_PARSE: i32 = -2;
pub const KAIRYU_MB_ERR_TOO_SMALL: i32 = -3;

/// C-ABI representation of [`HostMemory`].
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KairyuHostMemory {
    pub total_bytes: u64,
    pub available_bytes: u64,
    pub cgroup_limit_bytes: u64,
    pub has_cgroup_limit: u8,
}

impl From<HostMemory> for KairyuHostMemory {
    fn from(h: HostMemory) -> Self {
        match h.cgroup_limit_bytes {
            Some(lim) => Self {
                total_bytes: h.total_bytes,
                available_bytes: h.available_bytes,
                cgroup_limit_bytes: lim,
                has_cgroup_limit: 1,
            },
            None => Self {
                total_bytes: h.total_bytes,
                available_bytes: h.available_bytes,
                cgroup_limit_bytes: 0,
                has_cgroup_limit: 0,
            },
        }
    }
}

impl From<KairyuHostMemory> for HostMemory {
    fn from(h: KairyuHostMemory) -> Self {
        Self {
            total_bytes: h.total_bytes,
            available_bytes: h.available_bytes,
            cgroup_limit_bytes: (h.has_cgroup_limit != 0).then_some(h.cgroup_limit_bytes),
        }
    }
}

/// C-ABI representation of [`ResourceDefaults`].
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KairyuResourceDefaults {
    pub host: KairyuHostMemory,
    pub tier: u32,
    pub budget_mode: u32,
    pub effective_budget_bytes: u64,
    pub cache_bytes: usize,
    pub chunk_size: usize,
    pub bgzf_batch_blocks: usize,
    pub max_threads: usize,
    pub sort_per_thread_bytes: usize,
}

impl From<ResourceDefaults> for KairyuResourceDefaults {
    fn from(d: ResourceDefaults) -> Self {
        Self {
            host: d.host.into(),
            tier: d.tier as u32,
            budget_mode: d.budget_mode as u32,
            effective_budget_bytes: d.effective_budget_bytes,
            cache_bytes: d.cache_bytes,
            chunk_size: d.chunk_size,
            bgzf_batch_blocks: d.bgzf_batch_blocks,
            max_threads: d.max_threads,
            sort_per_thread_bytes: d.sort_per_thread_bytes,
        }
    }
}

/// C-ABI representation of [`crate::PoolStats`].
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KairyuPoolStats {
    pub mode: u32,
    pub limit_bytes: usize,
    pub current_reserved_bytes: usize,
    pub peak_reserved_bytes: usize,
    pub grant_count: u64,
    pub rejection_count: u64,
}

/// Opaque C handle owning an [`AccountedBudgetPool`].
pub struct KairyuBudgetPool {
    inner: AccountedBudgetPool,
}

/// Opaque C handle owning an RAII [`MemoryReservation`].
pub struct KairyuMemoryReservation {
    inner: MemoryReservation,
}

/// Parse a NUL-terminated human-readable memory size string into bytes.
///
/// # Safety
/// `text` must be a valid NUL-terminated C string and `out_bytes` must be a
/// non-null writable pointer.
#[no_mangle]
pub unsafe extern "C" fn kairyu_parse_memory_size(
    text: *const c_char,
    out_bytes: *mut u64,
) -> i32 {
    if text.is_null() || out_bytes.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    let Ok(s) = CStr::from_ptr(text).to_str() else {
        return KAIRYU_MB_ERR_PARSE;
    };
    match parse_memory_size(s) {
        Ok(bytes) => {
            *out_bytes = bytes;
            KAIRYU_MB_OK
        }
        Err(_) => KAIRYU_MB_ERR_PARSE,
    }
}

/// Detect current host or container memory and write it to `out_mem`.
///
/// # Safety
/// `out_mem` must be a non-null writable pointer.
#[no_mangle]
pub unsafe extern "C" fn kairyu_detect_host_memory(out_mem: *mut KairyuHostMemory) -> i32 {
    if out_mem.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    *out_mem = detect_host_memory().into();
    KAIRYU_MB_OK
}

/// Classify a [`KairyuHostMemory`] reading plus optional explicit budget (`0` = none)
/// into a [`MemoryTier`] discriminant (`0..=3`).
///
/// # Safety
/// `host` must be a valid non-null pointer.
#[no_mangle]
pub unsafe extern "C" fn kairyu_classify_memory_tier(
    host: *const KairyuHostMemory,
    explicit_budget_bytes: u64,
) -> u32 {
    if host.is_null() {
        return MemoryTier::Tier8GiB as u32;
    }
    let h: HostMemory = (*host).into();
    let explicit = (explicit_budget_bytes > 0).then_some(explicit_budget_bytes);
    MemoryTier::classify(h, explicit) as u32
}

/// Compute conservative resource defaults from an explicit [`KairyuHostMemory`]
/// reading, optional explicit byte budget (`0` = automatic), and CPU count.
///
/// # Safety
/// `host` and `out_defaults` must be valid non-null pointers.
#[no_mangle]
pub unsafe extern "C" fn kairyu_compute_resource_defaults(
    host: *const KairyuHostMemory,
    explicit_budget_bytes: u64,
    cpus: usize,
    out_defaults: *mut KairyuResourceDefaults,
) -> i32 {
    if host.is_null() || out_defaults.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    let h: HostMemory = (*host).into();
    let explicit = (explicit_budget_bytes > 0).then_some(explicit_budget_bytes);
    *out_defaults = compute_defaults(h, explicit, cpus).into();
    KAIRYU_MB_OK
}

/// Detect live host memory and CPUs and write conservative defaults to `out_defaults`.
///
/// # Safety
/// `out_defaults` must be a valid non-null writable pointer.
#[no_mangle]
pub unsafe extern "C" fn kairyu_detect_resource_defaults(
    explicit_budget_bytes: u64,
    out_defaults: *mut KairyuResourceDefaults,
) -> i32 {
    if out_defaults.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    let explicit = (explicit_budget_bytes > 0).then_some(explicit_budget_bytes);
    *out_defaults = detect_defaults(explicit).into();
    KAIRYU_MB_OK
}

/// Compute safe per-thread sort memory from a total advisory process budget.
///
/// # Safety
/// `out_per_thread_bytes` must be a valid non-null writable pointer.
#[no_mangle]
pub unsafe extern "C" fn kairyu_compute_sort_per_thread_bytes(
    total_budget_bytes: u64,
    n_threads: usize,
    is_template_coord: i32,
    out_per_thread_bytes: *mut usize,
) -> i32 {
    if out_per_thread_bytes.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    match compute_sort_per_thread_bytes(total_budget_bytes, n_threads, is_template_coord != 0) {
        Ok(bytes) => {
            *out_per_thread_bytes = bytes;
            KAIRYU_MB_OK
        }
        Err(BudgetError::TooSmall { .. }) => KAIRYU_MB_ERR_TOO_SMALL,
        Err(_) => KAIRYU_MB_ERR_INVALID_ARG,
    }
}

/// Allocate a new [`AccountedBudgetPool`] handle. Must be freed with [`kairyu_budget_pool_free`].
/// Returns null if `mode` is not a valid [`BudgetMode`] discriminant (`0..=2`).
#[no_mangle]
pub extern "C" fn kairyu_budget_pool_new(limit_bytes: usize, mode: u32) -> *mut KairyuBudgetPool {
    let Some(budget_mode) = BudgetMode::from_u32(mode) else {
        return std::ptr::null_mut();
    };
    Box::into_raw(Box::new(KairyuBudgetPool {
        inner: AccountedBudgetPool::with_mode(limit_bytes, budget_mode),
    }))
}

/// Free a pool handle previously returned by [`kairyu_budget_pool_new`].
/// Safe to pass null. Active reservations continue to release cleanly on drop.
///
/// # Safety
/// `pool` must be either null or a live pointer returned by [`kairyu_budget_pool_new`].
#[no_mangle]
pub unsafe extern "C" fn kairyu_budget_pool_free(pool: *mut KairyuBudgetPool) {
    if !pool.is_null() {
        drop(Box::from_raw(pool));
    }
}

/// Attempt to atomically reserve `bytes` from `pool`.
/// Returns a heap handle on success (release with [`kairyu_memory_reservation_release`])
/// or null if the reservation would exceed the pool ceiling.
///
/// # Safety
/// `pool` must be a valid non-null pointer returned by [`kairyu_budget_pool_new`].
#[no_mangle]
pub unsafe extern "C" fn kairyu_budget_pool_try_reserve(
    pool: *const KairyuBudgetPool,
    bytes: usize,
) -> *mut KairyuMemoryReservation {
    if pool.is_null() {
        return std::ptr::null_mut();
    }
    match (*pool).inner.try_reserve(bytes) {
        Some(res) => Box::into_raw(Box::new(KairyuMemoryReservation { inner: res })),
        None => std::ptr::null_mut(),
    }
}

/// Return the number of bytes held by `res` (or `0` if `res` is null).
///
/// # Safety
/// `res` must be null or a valid live pointer from [`kairyu_budget_pool_try_reserve`].
#[no_mangle]
pub unsafe extern "C" fn kairyu_memory_reservation_bytes(
    res: *const KairyuMemoryReservation,
) -> usize {
    if res.is_null() {
        return 0;
    }
    (*res).inner.bytes()
}

/// Release a reservation handle and atomically return its bytes to the pool.
/// Safe to pass null.
///
/// # Safety
/// `res` must be null or a live pointer returned by [`kairyu_budget_pool_try_reserve`].
#[no_mangle]
pub unsafe extern "C" fn kairyu_memory_reservation_release(res: *mut KairyuMemoryReservation) {
    if !res.is_null() {
        drop(Box::from_raw(res));
    }
}

/// Query current pool statistics into `out_stats`.
///
/// # Safety
/// `pool` and `out_stats` must be valid non-null pointers.
#[no_mangle]
pub unsafe extern "C" fn kairyu_budget_pool_stats(
    pool: *const KairyuBudgetPool,
    out_stats: *mut KairyuPoolStats,
) -> i32 {
    if pool.is_null() || out_stats.is_null() {
        return KAIRYU_MB_ERR_INVALID_ARG;
    }
    let s = (*pool).inner.stats();
    *out_stats = KairyuPoolStats {
        mode: s.mode as u32,
        limit_bytes: s.limit_bytes,
        current_reserved_bytes: s.current_reserved_bytes,
        peak_reserved_bytes: s.peak_reserved_bytes,
        grant_count: s.grant_count,
        rejection_count: s.rejection_count,
    };
    KAIRYU_MB_OK
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CString;

    #[test]
    fn ffi_roundtrip_and_header_sync() {
        let root_hdr = include_bytes!("../../../include/kairyu_mem_budget.h");
        let crate_hdr = include_bytes!("../include/kairyu_mem_budget.h");
        assert_eq!(root_hdr, crate_hdr, "workspace and crate C headers must match");

        unsafe {
            let s = CString::new("1.5G").unwrap();
            let mut parsed = 0u64;
            assert_eq!(kairyu_parse_memory_size(s.as_ptr(), &mut parsed), KAIRYU_MB_OK);
            assert_eq!(parsed, 1536 * crate::MIB);

            let mut host = KairyuHostMemory {
                total_bytes: 0,
                available_bytes: 0,
                cgroup_limit_bytes: 0,
                has_cgroup_limit: 0,
            };
            assert_eq!(kairyu_detect_host_memory(&mut host), KAIRYU_MB_OK);
            assert!(host.total_bytes > 0);

            let pool = kairyu_budget_pool_new(2048, BudgetMode::Accounted as u32);
            assert!(!pool.is_null());
            let r1 = kairyu_budget_pool_try_reserve(pool, 1024);
            assert!(!r1.is_null());
            assert_eq!(kairyu_memory_reservation_bytes(r1), 1024);
            assert!(kairyu_budget_pool_try_reserve(pool, 1500).is_null());

            let mut stats = KairyuPoolStats {
                mode: 0,
                limit_bytes: 0,
                current_reserved_bytes: 0,
                peak_reserved_bytes: 0,
                grant_count: 0,
                rejection_count: 0,
            };
            assert_eq!(kairyu_budget_pool_stats(pool, &mut stats), KAIRYU_MB_OK);
            assert_eq!(stats.current_reserved_bytes, 1024);
            assert_eq!(stats.peak_reserved_bytes, 1024);
            assert_eq!(stats.rejection_count, 1);

            kairyu_memory_reservation_release(r1);
            assert_eq!(kairyu_budget_pool_stats(pool, &mut stats), KAIRYU_MB_OK);
            assert_eq!(stats.current_reserved_bytes, 0);
            kairyu_budget_pool_free(pool);
        }
    }
}
