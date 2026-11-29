# Third-Party Notices

Kairyu Core (`0.1.0-rc.1`) is dual-licensed under `MIT OR Apache-2.0` (see `LICENSE-MIT` and `LICENSE-APACHE`).

## External Cargo crates (`14` crates, `0` copyleft crates, `0` `libhts` crates)

All external Rust dependencies resolved by `cargo metadata --format-version 1` carry permissive licenses (`MIT`, `Apache-2.0`, or `Unlicense`):

| Crate | Version | License | Role |
| :--- | :--- | :--- | :--- |
| `cc` | `1.12.0` | `MIT OR Apache-2.0` | Build-time C compiler driver for `libdeflate-sys` |
| `crossbeam-deque` | `0.8.8` | `MIT OR Apache-2.0` | Work-stealing deque used by `rayon-core` |
| `crossbeam-epoch` | `0.9.21` | `MIT OR Apache-2.0` | Epoch memory reclamation used by `crossbeam-deque` |
| `crossbeam-utils` | `0.8.23` | `MIT OR Apache-2.0` | Concurrency primitives used by `rayon` |
| `either` | `1.19.0` | `MIT OR Apache-2.0` | Sum type used by `rayon` |
| `find-msvc-tools` | `0.1.16` | `MIT OR Apache-2.0` | Build-time toolchain helper for `cc` |
| `libc` | `0.2.191` | `MIT OR Apache-2.0` | POSIX and macOS `sysctl` bindings for `kairyu-mem-budget` and `memmap2` |
| `libdeflate-sys` | `1.26.1` | `Apache-2.0` (vendored `libdeflate`: `MIT`) | Vendored C `libdeflate` inflate, deflate, and CRC32 implementation |
| `libdeflater` | `1.26.1` | `Apache-2.0` | Safe Rust bindings over `libdeflate-sys` |
| `memchr` | `2.8.3` | `Unlicense OR MIT` | SIMD byte scanning for `.fai` indexing and BAM NUL-terminated fields |
| `memmap2` | `0.9.12` | `MIT OR Apache-2.0` | Read-only memory-mapped file access for `kairyu-faidx-io` |
| `rayon` | `1.12.0` | `MIT OR Apache-2.0` | Bounded parallel BGZF block decompression and compression |
| `rayon-core` | `1.13.0` | `MIT OR Apache-2.0` | Scoped thread-pool runtime for `rayon` |
| `shlex` | `2.0.1` | `MIT OR Apache-2.0` | Build-time shell argument quoting for `cc` |

## Upstream vendored C library inside `libdeflate-sys`

- **libdeflate** (vendored by `libdeflate-sys 1.26.1`): licensed under the MIT License (`Copyright 2016 Eric Biggers`).
