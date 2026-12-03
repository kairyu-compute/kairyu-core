# Kairyu Core provides three optional, dual-licensed Rust execution primitives

`Kairyu Core` (`0.1.0-rc.1`) is an open-source release-candidate Rust Cargo workspace that packages three shared execution primitives extracted under the Two-Consumer Rule: host and container memory budgeting, zero-copy parallel BAM/BGZF I/O, and SIMD-indexed FASTA/BGZF slicing.

All three crates are dual-licensed under `MIT OR Apache-2.0`, link zero `libhts` libraries, and pull only strictly permissive dependencies (`14` external Cargo crates total; `0` GPL, AGPL, LGPL, MPL, or CDDL crates).

## Workspace crates cover memory budgeting, BAM I/O, and FASTA indexing

| Crate | Purpose | Direct external dependencies | Linkage and FFI |
| :--- | :--- | :--- | :--- |
| `kairyu-mem-budget` | Host/cgroup RAM detection, 4-tier resource defaults, human size parser, and lock-free RAII `AccountedBudgetPool` | `libc` | Rust `rlib` + C `staticlib` (`include/kairyu_mem_budget.h`) |
| `kairyu-bam-io` | Parallel `libdeflater` + `rayon` BGZF reader/writer, zero-copy `BamRecordView`, `FilterSpec` pre-filtering, `BamHeader`, and native `BaiIndex` | `kairyu-mem-budget`, `libdeflater`, `memchr`, `rayon` | Pure Rust, zero `libhts` |
| `kairyu-faidx-io` | SIMD `memchr` `.fai` builder, parallel BGZF `.gzi`/`.fai` builder, `kairyu-mem-budget`-sized `O(1)` LRU `BgzfFastaReader`, `memmap2` `IndexedFasta`, and LUT IUPAC complement | `kairyu-mem-budget`, `libdeflater`, `memchr`, `memmap2`, `rayon` | Pure Rust, zero `libhts` |

## Memory budgeting enforces explicit modes and RAII byte accounting

`kairyu-mem-budget` implements three explicit enforcement levels (`BudgetMode::Advisory`, `BudgetMode::Accounted`, and `BudgetMode::Enforced`).

- `detect_host_memory()` reads macOS `sysctl` (`hw.memsize`) and Mach `vm_statistics64`, or Linux `/proc/meminfo` combined with the tightest active `cgroup v2` (`memory.max` / `memory.current`) or `cgroup v1` (`memory.limit_in_bytes` / `memory.usage_in_bytes`) ceiling.
- `MemoryTier::classify()` maps effective memory into `Tier8GiB`, `Tier16GiB`, `Tier32GiB`, or `Tier64GiBPlus`, and `compute_defaults()` returns conservative `cache_bytes`, `chunk_size`, `bgzf_batch_blocks`, `max_threads`, and `sort_per_thread_bytes`.
- `AccountedBudgetPool` implements `MemoryController` with lock-free CAS accounting, peak watermark tracking, rejection counts, and RAII `MemoryReservation` handles whose `Drop` implementation atomically returns bytes to the pool.
- `parse_memory_size()` parses human size strings such as `512K`, `2G`, `4GiB`, `1.5G`, and raw integer byte counts using binary (`1024^n`) units.

### C, C++, and Go tools link `kairyu-mem-budget` directly via `include/kairyu_mem_budget.h`

Build the static library and link it against any C11 translation unit:

```sh
cargo build --release -p kairyu-mem-budget
cc -std=c11 -Iinclude tests/c_abi_test.c target/release/libkairyu_mem_budget.a -o c_abi_test_bin
./c_abi_test_bin
```

On Linux, append `-lpthread -ldl -lm` to the link line.

## Zero-copy BAM I/O pre-filters records before decoding variable payloads

`kairyu-bam-io` processes BGZF-compressed BAM files without `libhts`:

- `BgzfReader` and `BgzfWriter` decompress and compress blocks in parallel with `libdeflater` and a bounded `rayon` pool, verify the trailing 28-byte BGZF EOF marker (`verify_bgzf_eof`), and accept an optional `Arc<AccountedBudgetPool>` to cap in-flight batch memory.
- `FilterSpec` checks `include_flags`, `exclude_flags`, and `min_mapq` directly against raw record bytes before constructing a `BamRecordView`.
- `BamRecordView<'a>` borrows directly from raw decompressed BAM slices, exposing O(1) fixed-header accessors (`ref_id`, `pos`, `mapq`, `flag`, `l_read_name`, `n_cigar_op`, `l_seq`, `next_ref_id`, `next_pos`, `tlen`), zero-alloc `read_name()`, `cigar_ops()`, `effective_cigar_ops()` (handling `CG:B,I` long CIGARs), `reference_end()`, selective single-pass `aux_tag([u8; 2])`, and optional ARM64 NEON sequence decoding (`disable-neon` selects the scalar fallback).
- `BamHeader`, `BaiIndex`, and `flagstat_bam_path` match `samtools idxstats` and `samtools flagstat` with zero differences.

## Indexed FASTA I/O matches `samtools faidx` across plain and BGZF files

`kairyu-faidx-io` unifies reference sequence indexing and slicing:

- `build_fai()` and `FaiScanner` use SIMD `memchr` scanning to generate `.fai` indices matching `samtools faidx` byte-for-byte.
- `build_bgzf_indices()` scans BGZF block boundaries, decompresses blocks in bounded parallel batches, and writes htslib-compatible `.fai` and `.gzi` files.
- `BgzfFastaReader` sizes its `O(1)` LRU block cache and worker threads automatically from `kairyu-mem-budget`, or binds every cached block to an RAII reservation in a shared `AccountedBudgetPool`.
- `IndexedFasta` reads plain FASTA files via read-only `memmap2` (and dispatches BGZF files to `BgzfFastaReader`), exposing `fetch()`, `fetch_1based()`, `fetch_many()`, `iter_fetch_many()`, `windowed_iter()`, and LUT IUPAC `complement()` / `reverse_complement()`.

## Verification commands run unit, parity, lint, doc, C-ABI, and license checks

```sh
cargo test --workspace --release
cargo test -p kairyu-bam-io --release --features disable-neon
cargo clippy --workspace --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps
```

Set `KAIRYU_FIXTURES_DIR` to a local directory containing `aligned_4c.bam`, `aligned_4c.bam.bai`, `genome_4c.fa`, `genome_4c.fa.fai`, `genome_4c.fa.gz`, `genome_4c.fa.gz.fai`, and `genome_4c.fa.gz.gzi` to run the external fixture parity tests alongside the built-in synthetic `samtools` parity tests.

## License

Dual-licensed under either of:

- MIT License ([LICENSE-MIT](LICENSE-MIT))
- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))

at your option. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for the complete external dependency inventory.
