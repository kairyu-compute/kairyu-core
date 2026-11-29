use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;

use kairyu_faidx_io::{
    build_bgzf_indices, build_fai, complement, format_fai, read_fai, reverse_complement,
    BgzfFastaReader, IndexedFasta,
};
use kairyu_mem_budget::{AccountedBudgetPool, MemoryController};
use libdeflater::{CompressionLvl, Compressor};

fn samtools_available() -> bool {
    Command::new("samtools")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
}

fn make_bgzf_block(raw: &[u8]) -> Vec<u8> {
    let mut comp = Compressor::new(CompressionLvl::default());
    let mut gz = vec![0u8; comp.gzip_compress_bound(raw.len())];
    let written = comp.gzip_compress(raw, &mut gz).unwrap();
    gz.truncate(written);
    let tail = &gz[10..];
    let bsize = (12 + 6 + tail.len() - 1) as u16;
    let mut block = Vec::with_capacity(bsize as usize + 1);
    block.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 255]);
    block.extend_from_slice(&6u16.to_le_bytes());
    block.extend_from_slice(b"BC");
    block.extend_from_slice(&2u16.to_le_bytes());
    block.extend_from_slice(&bsize.to_le_bytes());
    block.extend_from_slice(tail);
    block
}

fn parse_samtools_faidx_output(stdout: &[u8]) -> Vec<Vec<u8>> {
    let mut seqs = Vec::new();
    let mut cur: Option<Vec<u8>> = None;
    for line in stdout.split(|&b| b == b'\n') {
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(s) = cur.take() {
                seqs.push(s);
            }
            cur = Some(Vec::new());
        } else if let Some(ref mut s) = cur {
            let trimmed = line.strip_suffix(b"\r").unwrap_or(line);
            s.extend_from_slice(trimmed);
        }
    }
    if let Some(s) = cur {
        seqs.push(s);
    }
    seqs
}

fn generate_random_regions(records: &[(String, u64)], count: usize) -> Vec<(String, u64, u64)> {
    let mut seed: u64 = 0x5EED_C0DE_1234_5678;
    let mut next_u64 = || -> u64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };

    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let (ref name, len) = records[i % records.len()];
        let span = match i % 5 {
            0 => 1 + (next_u64() % 40),       // single-line
            1 => 80 + (next_u64() % 400),     // multi-line
            2 => 500 + (next_u64() % 2000),   // larger slice
            3 => 1 + (next_u64() % 120),      // near start or end
            _ => 50 + (next_u64() % 300),
        }
        .min(len);
        let max_start = len - span;
        let start = if i % 5 == 3 && i % 2 == 0 {
            0
        } else if i % 5 == 3 {
            max_start
        } else if max_start == 0 {
            0
        } else {
            next_u64() % (max_start + 1)
        };
        out.push((name.clone(), start, start + span));
    }
    out
}

fn verify_1000_slices_against_samtools(plain_fa: &Path, bgzf_fa: &Path, work_dir: &Path) {
    let plain_reader = IndexedFasta::open_plain(plain_fa).unwrap();
    let pool = Arc::new(AccountedBudgetPool::new(4 * 1024 * 1024));
    let bgzf_reader = BgzfFastaReader::open_with_pool(bgzf_fa, Arc::clone(&pool), Some(4)).unwrap();

    let contigs: Vec<(String, u64)> = plain_reader
        .records()
        .iter()
        .map(|r| (r.name.clone(), r.rlen))
        .collect();
    let regions = generate_random_regions(&contigs, 1000);

    // 1. Plain mmap vs BGZF LRU batch & streaming fetch_many must match 100%.
    let plain_seqs = plain_reader.fetch_many(&regions).unwrap();
    let bgzf_seqs = bgzf_reader.fetch_many(&regions).unwrap();
    assert_eq!(plain_seqs, bgzf_seqs, "plain mmap and BGZF slices diverged");

    let streamed: Vec<Vec<u8>> = plain_reader
        .iter_fetch_many(&regions, 128)
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(plain_seqs, streamed, "iter_fetch_many diverged from fetch_many");

    assert!(pool.peak_reserved_bytes() <= pool.limit_bytes());
    drop(bgzf_reader);
    assert_eq!(pool.current_reserved_bytes(), 0);

    // 2. Compare all 1,000 slices and reverse-complement against `samtools faidx`.
    let reg_file = work_dir.join("regions_1000.txt");
    {
        let mut f = std::fs::File::create(&reg_file).unwrap();
        for (name, start0, end0) in &regions {
            writeln!(f, "{}:{}-{}", name, start0 + 1, end0).unwrap();
        }
    }

    let out_fwd = Command::new("samtools")
        .args(["faidx", "-r"])
        .arg(&reg_file)
        .arg(plain_fa)
        .output()
        .expect("samtools faidx failed");
    assert!(out_fwd.status.success());
    let samtools_fwd = parse_samtools_faidx_output(&out_fwd.stdout);
    assert_eq!(samtools_fwd.len(), 1000);
    assert_eq!(
        plain_seqs, samtools_fwd,
        "1,000 random forward slices did not match samtools faidx"
    );

    let out_rc = Command::new("samtools")
        .args(["faidx", "-i", "-r"])
        .arg(&reg_file)
        .arg(bgzf_fa)
        .output()
        .expect("samtools faidx -i failed");
    assert!(out_rc.status.success());
    let samtools_rc = parse_samtools_faidx_output(&out_rc.stdout);
    assert_eq!(samtools_rc.len(), 1000);
    let our_rc: Vec<Vec<u8>> = plain_seqs
        .iter()
        .map(|s| reverse_complement(s).unwrap())
        .collect();
    assert_eq!(
        our_rc, samtools_rc,
        "1,000 random reverse-complement slices did not match samtools faidx -i"
    );
}

#[test]
fn synthetic_plain_and_bgzf_fasta_match_samtools_1000_slices() {
    let dir = std::env::temp_dir().join(format!("kairyu_faidx_synth_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let plain_fa = dir.join("synth.fa");
    let bgzf_fa = dir.join("synth.fa.gz");

    let mut raw = Vec::new();
    let alphabet = *b"ACGTacgtNRYWSKMBDHV";
    for (c_idx, &(name, lines)) in [("chr1", 1800usize), ("chr2", 1200), ("chr3", 900)]
        .iter()
        .enumerate()
    {
        raw.extend_from_slice(format!(">{name} synthetic contig {c_idx}\n").as_bytes());
        for line_i in 0..lines {
            let len = if line_i + 1 == lines { 47 } else { 80 };
            for j in 0..len {
                let b = alphabet[(c_idx * 13 + line_i * 7 + j * 5) % alphabet.len()];
                raw.push(b);
            }
            raw.push(b'\n');
        }
    }
    std::fs::write(&plain_fa, &raw).unwrap();

    let mut bgzf_bytes = Vec::new();
    for chunk in raw.chunks(65_000) {
        bgzf_bytes.extend_from_slice(&make_bgzf_block(chunk));
    }
    bgzf_bytes.extend_from_slice(&make_bgzf_block(b""));
    std::fs::write(&bgzf_fa, &bgzf_bytes).unwrap();

    // Build .fai and .gzi with kairyu-faidx-io
    let our_plain_fai = dir.join("our_plain.fai");
    let plain_recs = build_fai(&plain_fa, Some(&our_plain_fai)).unwrap();

    let our_gz_fai = dir.join("our_gz.fai");
    let our_gz_gzi = dir.join("our_gz.gzi");
    let (gz_recs, _) =
        build_bgzf_indices(&bgzf_fa, Some(&our_gz_fai), Some(&our_gz_gzi), 512 * 1024, None, 2)
            .unwrap();
    assert_eq!(plain_recs, gz_recs.unwrap());

    // Complement + windowed_iter sanity
    let reader = IndexedFasta::open(&bgzf_fa).unwrap();
    assert!(reader.is_bgzf());
    let first_win = reader.windowed_iter("chr3", 500, 500).unwrap().next().unwrap().unwrap();
    assert_eq!(first_win.seq.len(), 500);
    assert_eq!(
        complement(&complement(&first_win.seq).unwrap()).unwrap(),
        first_win.seq
    );

    if samtools_available() {
        assert!(Command::new("samtools")
            .args(["faidx"])
            .arg(&plain_fa)
            .status()
            .unwrap()
            .success());
        assert!(Command::new("samtools")
            .args(["faidx"])
            .arg(&bgzf_fa)
            .status()
            .unwrap()
            .success());

        assert_eq!(
            std::fs::read(&our_plain_fai).unwrap(),
            std::fs::read(dir.join("synth.fa.fai")).unwrap(),
            "plain .fai must match samtools faidx byte-for-byte"
        );
        assert_eq!(
            std::fs::read(&our_gz_fai).unwrap(),
            std::fs::read(dir.join("synth.fa.gz.fai")).unwrap(),
            "BGZF .fai must match samtools faidx byte-for-byte"
        );
        assert_eq!(
            std::fs::read(&our_gz_gzi).unwrap(),
            std::fs::read(dir.join("synth.fa.gz.gzi")).unwrap(),
            "BGZF .gzi must match samtools faidx byte-for-byte"
        );

        verify_1000_slices_against_samtools(&plain_fa, &bgzf_fa, &dir);
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fixture_genome_4c_matches_samtools_faidx_zero_diff() {
    let Ok(dir_str) = std::env::var("KAIRYU_FIXTURES_DIR") else {
        return;
    };
    let fixtures = PathBuf::from(dir_str);
    let plain_fa = fixtures.join("genome_4c.fa");
    let plain_fai = fixtures.join("genome_4c.fa.fai");
    let bgzf_fa = fixtures.join("genome_4c.fa.gz");
    let bgzf_fai = fixtures.join("genome_4c.fa.gz.fai");
    let bgzf_gzi = fixtures.join("genome_4c.fa.gz.gzi");

    assert!(plain_fa.is_file(), "missing {}", plain_fa.display());
    assert!(bgzf_fa.is_file(), "missing {}", bgzf_fa.display());
    assert!(samtools_available(), "samtools must be on PATH");

    let work = std::env::temp_dir().join(format!("kairyu_faidx_fix_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();

    // 1. Verify plain .fai matches fixture genome_4c.fa.fai byte-for-byte.
    let tmp_plain_fai = work.join("genome_4c.fa.fai");
    let built_plain = build_fai(&plain_fa, Some(&tmp_plain_fai)).unwrap();
    assert_eq!(
        format_fai(&built_plain),
        std::fs::read_to_string(&plain_fai).unwrap(),
        "plain .fai differs from genome_4c.fa.fai"
    );
    assert_eq!(read_fai(&plain_fai).unwrap(), built_plain);

    // 2. Verify BGZF .fai and .gzi match fixture files byte-for-byte.
    let tmp_gz_fai = work.join("genome_4c.fa.gz.fai");
    let tmp_gz_gzi = work.join("genome_4c.fa.gz.gzi");
    let (built_gz, _) =
        build_bgzf_indices(&bgzf_fa, Some(&tmp_gz_fai), Some(&tmp_gz_gzi), 4 * 1024 * 1024, None, 4)
            .unwrap();
    assert_eq!(
        format_fai(&built_gz.unwrap()),
        std::fs::read_to_string(&bgzf_fai).unwrap(),
        "BGZF .fai differs from genome_4c.fa.gz.fai"
    );
    assert_eq!(
        std::fs::read(&tmp_gz_gzi).unwrap(),
        std::fs::read(&bgzf_gzi).unwrap(),
        "BGZF .gzi differs from genome_4c.fa.gz.gzi"
    );

    // 3. Verify 1,000 random slices + reverse complement against samtools faidx with 0 diffs.
    verify_1000_slices_against_samtools(&plain_fa, &bgzf_fa, &work);

    let _ = std::fs::remove_dir_all(&work);
}
