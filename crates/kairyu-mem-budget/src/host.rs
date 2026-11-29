//! Host and container (Linux cgroup v2/v1, `/proc/meminfo`, macOS `sysctl` + `vm_statistics64`)
//! physical and available RAM detection.

use std::path::Path;

use crate::{GIB, KIB};

/// Detected host or container memory snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HostMemory {
    /// Effective total memory in bytes (clamped by container cgroup limit when present).
    pub total_bytes: u64,
    /// Estimated currently available memory in bytes (bounded by `total_bytes`).
    pub available_bytes: u64,
    /// Active Linux cgroup v2/v1 memory ceiling in bytes, if tighter than host RAM.
    pub cgroup_limit_bytes: Option<u64>,
}

/// Parse `/proc/meminfo` text and return `(total_bytes, available_bytes)`.
pub fn parse_proc_meminfo(content: &str) -> Option<(u64, u64)> {
    let mut mem_total_kb: Option<u64> = None;
    let mut mem_avail_kb: Option<u64> = None;
    let mut mem_free_kb: Option<u64> = None;
    let mut buffers_kb: Option<u64> = None;
    let mut cached_kb: Option<u64> = None;

    for line in content.lines() {
        let mut parts = line.split_whitespace();
        let Some(key) = parts.next() else {
            continue;
        };
        let Some(val_str) = parts.next() else {
            continue;
        };
        let Ok(val) = val_str.parse::<u64>() else {
            continue;
        };
        match key {
            "MemTotal:" => mem_total_kb = Some(val),
            "MemAvailable:" => mem_avail_kb = Some(val),
            "MemFree:" => mem_free_kb = Some(val),
            "Buffers:" => buffers_kb = Some(val),
            "Cached:" => cached_kb = Some(val),
            _ => {}
        }
    }

    let total = mem_total_kb?.saturating_mul(KIB);
    let avail_kb = mem_avail_kb.unwrap_or_else(|| {
        mem_free_kb
            .unwrap_or(0)
            .saturating_add(buffers_kb.unwrap_or(0))
            .saturating_add(cached_kb.unwrap_or(0))
    });
    let avail = avail_kb.saturating_mul(KIB).min(total);
    Some((total, avail))
}

/// Parse a Linux cgroup v2 or v1 memory limit file.
///
/// Returns `None` for `"max"`, empty text, kernel sentinel values (`>= 2^60`),
/// or limits greater than or equal to `host_total`.
pub fn parse_cgroup_limit_text(text: &str, host_total: u64) -> Option<u64> {
    let trimmed = text.trim();
    if trimmed.is_empty() || trimmed.eq_ignore_ascii_case("max") {
        return None;
    }
    let val: u64 = trimmed.parse().ok()?;
    if val == 0 || val >= (1u64 << 60) || (host_total > 0 && val >= host_total) {
        return None;
    }
    Some(val)
}

/// Combine host `(total, available)` bytes with an optional container cgroup limit and usage.
pub fn apply_cgroup_limits(
    host_total: u64,
    host_avail: u64,
    cgroup_limit: Option<u64>,
    cgroup_current: Option<u64>,
) -> HostMemory {
    if let Some(limit) = cgroup_limit {
        let eff_total = host_total.min(limit);
        let eff_avail = match cgroup_current {
            Some(used) => host_avail.min(limit.saturating_sub(used)).min(eff_total),
            None => host_avail.min(eff_total),
        };
        HostMemory {
            total_bytes: eff_total,
            available_bytes: eff_avail,
            cgroup_limit_bytes: Some(limit),
        }
    } else {
        HostMemory {
            total_bytes: host_total,
            available_bytes: host_avail.min(host_total),
            cgroup_limit_bytes: None,
        }
    }
}

/// Detect Linux memory from configurable `/proc/meminfo`, `/proc/self/cgroup`,
/// and `/sys/fs/cgroup` paths (pure filesystem helper for deterministic testing
/// across all operating systems).
pub fn detect_linux_memory_in(
    proc_meminfo: &Path,
    proc_self_cgroup: &Path,
    cgroup_root: &Path,
) -> Option<HostMemory> {
    let meminfo_text = std::fs::read_to_string(proc_meminfo).ok()?;
    let (host_total, host_avail) = parse_proc_meminfo(&meminfo_text)?;

    let mut tightest_limit: Option<u64> = None;
    let mut matching_current: Option<u64> = None;

    let mut v2_dirs = Vec::new();
    let mut v1_dirs = Vec::new();

    if let Ok(cg_text) = std::fs::read_to_string(proc_self_cgroup) {
        for line in cg_text.lines() {
            if let Some(rel) = line.strip_prefix("0::") {
                let rel_clean = rel.trim().trim_start_matches('/');
                if !rel_clean.is_empty() {
                    let mut cur = cgroup_root.join(rel_clean);
                    loop {
                        v2_dirs.push(cur.clone());
                        if cur == cgroup_root || !cur.pop() {
                            break;
                        }
                    }
                }
            } else {
                // cgroup v1 format: `<id>:<controllers>:<path>`
                let mut fields = line.splitn(3, ':');
                let _id = fields.next();
                let controllers = fields.next().unwrap_or("");
                let rel = fields.next().unwrap_or("").trim().trim_start_matches('/');
                if controllers.split(',').any(|c| c == "memory") && !rel.is_empty() {
                    let v1_base = cgroup_root.join("memory");
                    let mut cur = v1_base.join(rel);
                    loop {
                        v1_dirs.push(cur.clone());
                        if cur == v1_base || !cur.pop() {
                            break;
                        }
                    }
                }
            }
        }
    }

    if !v2_dirs.iter().any(|p| p == cgroup_root) {
        v2_dirs.push(cgroup_root.to_path_buf());
    }
    let v1_root = cgroup_root.join("memory");
    if !v1_dirs.iter().any(|p| p == &v1_root) {
        v1_dirs.push(v1_root);
    }

    // 1. Check cgroup v2 (`memory.max` and `memory.current`).
    for dir in &v2_dirs {
        if let Ok(txt) = std::fs::read_to_string(dir.join("memory.max")) {
            if let Some(lim) = parse_cgroup_limit_text(&txt, host_total) {
                if tightest_limit.is_none_or(|prev| lim < prev) {
                    tightest_limit = Some(lim);
                    matching_current = std::fs::read_to_string(dir.join("memory.current"))
                        .ok()
                        .and_then(|s| s.trim().parse::<u64>().ok());
                }
            }
        }
    }

    // 2. Check cgroup v1 (`memory.limit_in_bytes` and `memory.usage_in_bytes`).
    for dir in &v1_dirs {
        if let Ok(txt) = std::fs::read_to_string(dir.join("memory.limit_in_bytes")) {
            if let Some(lim) = parse_cgroup_limit_text(&txt, host_total) {
                if tightest_limit.is_none_or(|prev| lim < prev) {
                    tightest_limit = Some(lim);
                    matching_current = std::fs::read_to_string(dir.join("memory.usage_in_bytes"))
                        .ok()
                        .and_then(|s| s.trim().parse::<u64>().ok());
                }
            }
        }
    }

    Some(apply_cgroup_limits(
        host_total,
        host_avail,
        tightest_limit,
        matching_current,
    ))
}

#[cfg(target_os = "macos")]
fn detect_host_memory_os() -> HostMemory {
    let mut total_bytes: u64 = 0;
    let mut size = std::mem::size_of::<u64>();
    let name = b"hw.memsize\0";

    // SAFETY: Standard read-only sysctlbyname query for `hw.memsize` into an aligned u64.
    let rc = unsafe {
        libc::sysctlbyname(
            name.as_ptr().cast::<libc::c_char>(),
            (&mut total_bytes as *mut u64).cast::<libc::c_void>(),
            &mut size,
            std::ptr::null_mut(),
            0,
        )
    };
    if rc != 0 || total_bytes == 0 {
        total_bytes = 8 * GIB;
    }

    // SAFETY: Read-only POSIX sysconf query for OS page size.
    let page_size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    let page_bytes: u64 = if page_size > 0 {
        page_size as u64
    } else {
        16_384
    };

    #[repr(C)]
    #[derive(Default)]
    struct VmStat64 {
        free_count: u32,
        active_count: u32,
        inactive_count: u32,
        wire_count: u32,
        zero_fill_count: u64,
        reactivations: u64,
        pageins: u64,
        pageouts: u64,
        faults: u64,
        cow_faults: u64,
        lookups: u64,
        hits: u64,
        purges: u64,
        purgeable_count: u32,
        speculative_count: u32,
        decompressions: u64,
        compressions: u64,
        swapins: u64,
        swapouts: u64,
        compressor_page_count: u32,
        throttled_count: u32,
        external_page_count: u32,
        internal_page_count: u32,
        total_uncompressed_pages_in_compressor: u64,
    }

    const HOST_VM_INFO64: i32 = 4;
    let mut vm_info = VmStat64::default();
    let mut count: u32 = (std::mem::size_of::<VmStat64>() / std::mem::size_of::<u32>()) as u32;

    extern "C" {
        fn mach_host_self() -> u32;
        fn host_statistics64(
            host_priv: u32,
            flavor: i32,
            host_info_out: *mut i32,
            host_info_out_cnt: *mut u32,
        ) -> i32;
    }

    // SAFETY: Standard read-only Mach host_statistics64(HOST_VM_INFO64) query.
    let kr = unsafe {
        host_statistics64(
            mach_host_self(),
            HOST_VM_INFO64,
            (&mut vm_info as *mut VmStat64).cast::<i32>(),
            &mut count,
        )
    };

    let available_bytes = if kr == 0 {
        let avail_pages = (vm_info.free_count as u64)
            .saturating_add(vm_info.inactive_count as u64)
            .saturating_add(vm_info.speculative_count as u64);
        avail_pages.saturating_mul(page_bytes).min(total_bytes)
    } else {
        total_bytes / 2
    };

    HostMemory {
        total_bytes,
        available_bytes,
        cgroup_limit_bytes: None,
    }
}

#[cfg(target_os = "linux")]
fn detect_host_memory_os() -> HostMemory {
    detect_linux_memory_in(
        Path::new("/proc/meminfo"),
        Path::new("/proc/self/cgroup"),
        Path::new("/sys/fs/cgroup"),
    )
    .unwrap_or(HostMemory {
        total_bytes: 8 * GIB,
        available_bytes: 2 * GIB,
        cgroup_limit_bytes: None,
    })
}

#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn detect_host_memory_os() -> HostMemory {
    HostMemory {
        total_bytes: 8 * GIB,
        available_bytes: 2 * GIB,
        cgroup_limit_bytes: None,
    }
}

/// Detect current host or container physical and available memory.
pub fn detect_host_memory() -> HostMemory {
    detect_host_memory_os()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::MIB;

    #[test]
    fn parses_meminfo_and_fallback() {
        let txt = "MemTotal:       16777216 kB\nMemFree:         2097152 kB\nMemAvailable:   10485760 kB\n";
        assert_eq!(parse_proc_meminfo(txt), Some((16 * GIB, 10 * GIB)));

        let old_kernel = "MemTotal:       8388608 kB\nMemFree:        1048576 kB\nBuffers:         524288 kB\nCached:         1572864 kB\n";
        assert_eq!(parse_proc_meminfo(old_kernel), Some((8 * GIB, 3 * GIB)));
    }

    #[test]
    fn detects_cgroup_v2_and_v1_hierarchy() {
        let dir = std::env::temp_dir().join(format!(
            "kairyu_mb_cgroup_test_{}_{}",
            std::process::id(),
            std::thread::current().name().unwrap_or("main")
        ));
        let _ = std::fs::remove_dir_all(&dir);

        let cg_root = dir.join("cgroup");
        let cg_sub = cg_root.join("kubepods/pod42");
        std::fs::create_dir_all(&cg_sub).unwrap();
        std::fs::create_dir_all(cg_root.join("memory/docker/c1")).unwrap();

        let meminfo = dir.join("meminfo");
        std::fs::write(
            &meminfo,
            "MemTotal:       67108864 kB\nMemFree:        4194304 kB\nMemAvailable:   33554432 kB\n",
        )
        .unwrap();

        let self_cg = dir.join("self_cgroup");
        std::fs::write(&self_cg, "0::/kubepods/pod42\n4:memory:/docker/c1\n").unwrap();

        // cgroup v2 parent has 8 GiB, child has 4 GiB with 1.5 GiB used -> 2.5 GiB avail
        std::fs::write(cg_root.join("memory.max"), format!("{}\n", 8 * GIB)).unwrap();
        std::fs::write(cg_sub.join("memory.max"), format!("{}\n", 4 * GIB)).unwrap();
        std::fs::write(cg_sub.join("memory.current"), format!("{}\n", 1536 * MIB)).unwrap();

        let detected = detect_linux_memory_in(&meminfo, &self_cg, &cg_root).unwrap();
        assert_eq!(detected.total_bytes, 4 * GIB);
        assert_eq!(detected.available_bytes, 2560 * MIB);
        assert_eq!(detected.cgroup_limit_bytes, Some(4 * GIB));

        // Tighter cgroup v1 child limit (2 GiB with 512 MiB used -> 1.5 GiB avail) wins
        std::fs::write(
            cg_root.join("memory/docker/c1/memory.limit_in_bytes"),
            format!("{}\n", 2 * GIB),
        )
        .unwrap();
        std::fs::write(
            cg_root.join("memory/docker/c1/memory.usage_in_bytes"),
            format!("{}\n", 512 * MIB),
        )
        .unwrap();

        let detected_v1 = detect_linux_memory_in(&meminfo, &self_cg, &cg_root).unwrap();
        assert_eq!(detected_v1.total_bytes, 2 * GIB);
        assert_eq!(detected_v1.available_bytes, 1536 * MIB);
        assert_eq!(detected_v1.cgroup_limit_bytes, Some(2 * GIB));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn live_host_memory_is_sane() {
        let host = detect_host_memory();
        assert!(host.total_bytes >= 64 * MIB);
        assert!(host.available_bytes <= host.total_bytes);
    }
}
