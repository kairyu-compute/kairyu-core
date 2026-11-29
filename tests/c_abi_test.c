#include <assert.h>
#include <stdio.h>
#include <stdint.h>

#include "kairyu_mem_budget.h"

int main(void) {
    uint64_t bytes = 0;
    assert(kairyu_parse_memory_size("512K", &bytes) == KAIRYU_MB_OK);
    assert(bytes == 512ULL * 1024ULL);

    assert(kairyu_parse_memory_size("1.5G", &bytes) == KAIRYU_MB_OK);
    assert(bytes == 1536ULL * 1024ULL * 1024ULL);

    assert(kairyu_parse_memory_size("4GiB", &bytes) == KAIRYU_MB_OK);
    assert(bytes == 4ULL * 1024ULL * 1024ULL * 1024ULL);

    assert(kairyu_parse_memory_size("bad_unit", &bytes) == KAIRYU_MB_ERR_PARSE);
    assert(kairyu_parse_memory_size(NULL, &bytes) == KAIRYU_MB_ERR_INVALID_ARG);

    kairyu_host_memory_t host = {0};
    assert(kairyu_detect_host_memory(&host) == KAIRYU_MB_OK);
    assert(host.total_bytes >= 64ULL * 1024ULL * 1024ULL);
    assert(host.available_bytes <= host.total_bytes);

    kairyu_host_memory_t sim16 = {
        .total_bytes = 16ULL * 1024ULL * 1024ULL * 1024ULL,
        .available_bytes = 10ULL * 1024ULL * 1024ULL * 1024ULL,
        .cgroup_limit_bytes = 0,
        .has_cgroup_limit = 0
    };
    assert(kairyu_classify_memory_tier(&sim16, 0) == KAIRYU_TIER_16GIB);
    assert(kairyu_classify_memory_tier(&sim16, 2ULL * 1024ULL * 1024ULL * 1024ULL) == KAIRYU_TIER_8GIB);

    kairyu_resource_defaults_t defs = {0};
    assert(kairyu_detect_resource_defaults(0, &defs) == KAIRYU_MB_OK);
    assert(defs.cache_bytes >= 65536);
    assert(defs.chunk_size >= 256);
    assert(defs.max_threads >= 1);
    assert(defs.sort_per_thread_bytes >= (1U << 20));

    size_t per_thread = 0;
    assert(kairyu_compute_sort_per_thread_bytes(2ULL * 1024ULL * 1024ULL * 1024ULL, 4, 0, &per_thread) == KAIRYU_MB_OK);
    assert(per_thread > (1U << 20));
    assert(kairyu_compute_sort_per_thread_bytes(1024ULL, 4, 0, &per_thread) == KAIRYU_MB_ERR_TOO_SMALL);

    kairyu_budget_pool_t *pool = kairyu_budget_pool_new(4096, KAIRYU_BUDGET_ACCOUNTED);
    assert(pool != NULL);
    assert(kairyu_budget_pool_new(4096, 99) == NULL);

    kairyu_memory_reservation_t *r1 = kairyu_budget_pool_try_reserve(pool, 2048);
    assert(r1 != NULL);
    assert(kairyu_memory_reservation_bytes(r1) == 2048);

    kairyu_memory_reservation_t *r2 = kairyu_budget_pool_try_reserve(pool, 3000);
    assert(r2 == NULL);

    kairyu_pool_stats_t stats = {0};
    assert(kairyu_budget_pool_stats(pool, &stats) == KAIRYU_MB_OK);
    assert(stats.mode == KAIRYU_BUDGET_ACCOUNTED);
    assert(stats.limit_bytes == 4096);
    assert(stats.current_reserved_bytes == 2048);
    assert(stats.peak_reserved_bytes == 2048);
    assert(stats.grant_count == 1);
    assert(stats.rejection_count == 1);

    kairyu_memory_reservation_release(r1);
    assert(kairyu_budget_pool_stats(pool, &stats) == KAIRYU_MB_OK);
    assert(stats.current_reserved_bytes == 0);
    assert(stats.peak_reserved_bytes == 2048);

    kairyu_budget_pool_free(pool);

    printf("C-ABI kairyu_mem_budget test passed (host_total=%llu, tier=%u, max_threads=%zu).\n",
           (unsigned long long)host.total_bytes,
           defs.tier,
           defs.max_threads);
    return 0;
}
