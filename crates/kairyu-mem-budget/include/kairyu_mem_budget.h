/*
 * kairyu_mem_budget.h - C-ABI interface for kairyu-mem-budget (Kairyu Core 0.1.0-rc.1)
 *
 * Dual-licensed under MIT OR Apache-2.0.
 * Copyright (c) 2026 Kairyu Core contributors.
 */

#ifndef KAIRYU_MEM_BUDGET_H
#define KAIRYU_MEM_BUDGET_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define KAIRYU_MEM_BUDGET_VERSION "0.1.0-rc.1"

/* Return status codes */
#define KAIRYU_MB_OK              0
#define KAIRYU_MB_ERR_INVALID_ARG (-1)
#define KAIRYU_MB_ERR_PARSE       (-2)
#define KAIRYU_MB_ERR_TOO_SMALL   (-3)

/* Budget enforcement modes (matches Rust BudgetMode) */
typedef enum {
    KAIRYU_BUDGET_ADVISORY  = 0,
    KAIRYU_BUDGET_ACCOUNTED = 1,
    KAIRYU_BUDGET_ENFORCED  = 2
} kairyu_budget_mode_t;

/* Coarse host/effective RAM tiers (matches Rust MemoryTier) */
typedef enum {
    KAIRYU_TIER_8GIB      = 0,
    KAIRYU_TIER_16GIB     = 1,
    KAIRYU_TIER_32GIB     = 2,
    KAIRYU_TIER_64GIB_PLUS = 3
} kairyu_memory_tier_t;

/* Detected host or container memory snapshot */
typedef struct {
    uint64_t total_bytes;
    uint64_t available_bytes;
    uint64_t cgroup_limit_bytes;
    uint8_t  has_cgroup_limit;
} kairyu_host_memory_t;

/* Conservative defaults computed from host memory, cgroup limit, and optional budget */
typedef struct {
    kairyu_host_memory_t host;
    uint32_t tier;
    uint32_t budget_mode;
    uint64_t effective_budget_bytes;
    size_t   cache_bytes;
    size_t   chunk_size;
    size_t   bgzf_batch_blocks;
    size_t   max_threads;
    size_t   sort_per_thread_bytes;
} kairyu_resource_defaults_t;

/* Snapshot of accounted budget pool counters */
typedef struct {
    uint32_t mode;
    size_t   limit_bytes;
    size_t   current_reserved_bytes;
    size_t   peak_reserved_bytes;
    uint64_t grant_count;
    uint64_t rejection_count;
} kairyu_pool_stats_t;

/* Opaque handle types */
typedef struct kairyu_budget_pool kairyu_budget_pool_t;
typedef struct kairyu_memory_reservation kairyu_memory_reservation_t;

/*
 * Parse human-readable memory size strings (e.g. "512K", "2G", "4GiB", "1.5G").
 * Returns KAIRYU_MB_OK on success.
 */
int32_t kairyu_parse_memory_size(const char *text, uint64_t *out_bytes);

/*
 * Detect current host or container (Linux cgroup v2/v1 + /proc/meminfo,
 * macOS sysctl + Mach vm_statistics64) RAM.
 */
int32_t kairyu_detect_host_memory(kairyu_host_memory_t *out_mem);

/*
 * Classify a host memory snapshot and optional explicit budget (0 = none)
 * into a kairyu_memory_tier_t value.
 */
uint32_t kairyu_classify_memory_tier(
    const kairyu_host_memory_t *host,
    uint64_t explicit_budget_bytes);

/*
 * Compute conservative defaults for an explicit host memory reading and CPU count.
 * Pass explicit_budget_bytes = 0 for automatic host-derived sizing.
 */
int32_t kairyu_compute_resource_defaults(
    const kairyu_host_memory_t *host,
    uint64_t explicit_budget_bytes,
    size_t cpus,
    kairyu_resource_defaults_t *out_defaults);

/*
 * Detect live host memory and logical CPUs, then compute conservative defaults.
 * Pass explicit_budget_bytes = 0 for automatic host-derived sizing.
 */
int32_t kairyu_detect_resource_defaults(
    uint64_t explicit_budget_bytes,
    kairyu_resource_defaults_t *out_defaults);

/*
 * Compute safe per-thread sort memory from an advisory total process budget.
 */
int32_t kairyu_compute_sort_per_thread_bytes(
    uint64_t total_budget_bytes,
    size_t n_threads,
    int32_t is_template_coord,
    size_t *out_per_thread_bytes);

/*
 * Create a thread-safe accounted budget pool with the given limit and mode.
 * Returns NULL if mode is invalid. Free with kairyu_budget_pool_free().
 */
kairyu_budget_pool_t *kairyu_budget_pool_new(size_t limit_bytes, uint32_t mode);

/*
 * Free a budget pool handle. Safe to pass NULL.
 */
void kairyu_budget_pool_free(kairyu_budget_pool_t *pool);

/*
 * Atomically attempt to reserve bytes from pool.
 * Returns NULL if the limit would be exceeded. Release with
 * kairyu_memory_reservation_release().
 */
kairyu_memory_reservation_t *kairyu_budget_pool_try_reserve(
    const kairyu_budget_pool_t *pool,
    size_t bytes);

/*
 * Return bytes currently held by a reservation handle (0 if NULL).
 */
size_t kairyu_memory_reservation_bytes(const kairyu_memory_reservation_t *res);

/*
 * Release a reservation handle and atomically return its bytes to the pool.
 * Safe to pass NULL.
 */
void kairyu_memory_reservation_release(kairyu_memory_reservation_t *res);

/*
 * Snapshot current reserved bytes, peak watermark, grants, and rejections.
 */
int32_t kairyu_budget_pool_stats(
    const kairyu_budget_pool_t *pool,
    kairyu_pool_stats_t *out_stats);

#ifdef __cplusplus
}
#endif

#endif /* KAIRYU_MEM_BUDGET_H */
