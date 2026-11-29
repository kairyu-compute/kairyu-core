use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;

use kairyu_bam_io::{
    count_bam_path, encode_bam_header_bytes, flagstat_bam_path, read_bam_header_from_path,
    verify_bgzf_eof_path, AuxValue, BaiIndex, BamReader, BamRecordView, BgzfWriter, FilterSpec,
    Flagstat, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREAD1,
    BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, NT16_LUT,
};
use kairyu_mem_budget::{AccountedBudgetPool, MemoryController};

fn pack_seq(seq: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; seq.len().div_ceil(2)];
    for (i, &b) in seq.iter().enumerate() {
        let code = NT16_LUT.iter().position(|&x| x == b).unwrap_or(15) as u8;
        if (i & 1) == 0 {
            out[i >> 1] |= code << 4;
        } else {
            out[i >> 1] |= code;
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn make_bam_record(
    ref_id: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    next_ref_id: i32,
    next_pos: i32,
    tlen: i32,
    qname: &[u8],
    cigar: &[u32],
    seq: &[u8],
    aux: &[u8],
) -> Vec<u8> {
    let mut body = Vec::new();
    body.extend_from_slice(&ref_id.to_le_bytes());
    body.extend_from_slice(&pos.to_le_bytes());
    body.push((qname.len() + 1) as u8);
    body.push(mapq);
    body.extend_from_slice(&4681u16.to_le_bytes());
    body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    body.extend_from_slice(&flag.to_le_bytes());
    body.extend_from_slice(&(seq.len() as i32).to_le_bytes());
    body.extend_from_slice(&next_ref_id.to_le_bytes());
    body.extend_from_slice(&next_pos.to_le_bytes());
    body.extend_from_slice(&tlen.to_le_bytes());
    body.extend_from_slice(qname);
    body.push(0);
    for &c in cigar {
        body.extend_from_slice(&c.to_le_bytes());
    }
    body.extend_from_slice(&pack_seq(seq));
    body.extend(std::iter::repeat_n(30u8, seq.len()));
    body.extend_from_slice(aux);
    body
}

fn samtools_available() -> bool {
    Command::new("samtools")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
}

fn parse_samtools_flagstat(text: &str) -> Flagstat {
    let mut f = Flagstat::default();
    let lines: Vec<&str> = text.lines().collect();
    assert!(
        lines.len() >= 16,
        "unexpected samtools flagstat output:\n{text}"
    );
    let parse_pair = |line: &str| -> [u64; 2] {
        let mut it = line.split_whitespace();
        let pass: u64 = it.next().unwrap().parse().unwrap();
        let plus = it.next().unwrap();
        assert_eq!(plus, "+");
        let fail: u64 = it.next().unwrap().parse().unwrap();
        [pass, fail]
    };
    f.n_reads = parse_pair(lines[0]);
    f.n_primary = parse_pair(lines[1]);
    f.n_secondary = parse_pair(lines[2]);
    f.n_supp = parse_pair(lines[3]);
    f.n_dup = parse_pair(lines[4]);
    f.n_pdup = parse_pair(lines[5]);
    f.n_mapped = parse_pair(lines[6]);
    f.n_pmapped = parse_pair(lines[7]);
    f.n_pair_all = parse_pair(lines[8]);
    f.n_read1 = parse_pair(lines[9]);
    f.n_read2 = parse_pair(lines[10]);
    f.n_pair_good = parse_pair(lines[11]);
    f.n_pair_map = parse_pair(lines[12]);
    f.n_sgltn = parse_pair(lines[13]);
    f.n_diffchr = parse_pair(lines[14]);
    f.n_diffhigh = parse_pair(lines[15]);
    f
}

fn verify_bam_against_samtools(bam_path: &Path) {
    assert!(verify_bgzf_eof_path(bam_path).unwrap());

    let pool = Arc::new(AccountedBudgetPool::new(8 * 1024 * 1024));
    let header = read_bam_header_from_path(bam_path).unwrap();
    let bai = BaiIndex::load_for_bam(bam_path).unwrap();
    let idxstats = bai.idxstats(&header).unwrap();

    // 1. Verify idxstats matches `samtools idxstats` byte-for-byte.
    let out_idx = Command::new("samtools")
        .arg("idxstats")
        .arg(bam_path)
        .output()
        .expect("samtools idxstats failed");
    assert!(out_idx.status.success());
    let expected_idx = String::from_utf8(out_idx.stdout).unwrap();
    assert_eq!(idxstats.to_string(), expected_idx, "idxstats mismatch");

    // 2. Verify flagstat matches `samtools flagstat` across every counter.
    let got_flagstat = flagstat_bam_path(bam_path, 4, Some(Arc::clone(&pool))).unwrap();
    assert_eq!(pool.current_reserved_bytes(), 0);
    assert!(pool.peak_reserved_bytes() <= pool.limit_bytes());

    let out_flag = Command::new("samtools")
        .arg("flagstat")
        .arg(bam_path)
        .output()
        .expect("samtools flagstat failed");
    assert!(out_flag.status.success());
    let expected_flagstat = parse_samtools_flagstat(&String::from_utf8(out_flag.stdout).unwrap());
    assert_eq!(got_flagstat, expected_flagstat, "flagstat mismatch");

    // 3. Verify total read count and filtered count (-F 4 -q 20) match `samtools view -c`.
    let total_expected: u64 = String::from_utf8(
        Command::new("samtools")
            .args(["view", "-c"])
            .arg(bam_path)
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap()
    .trim()
    .parse()
    .unwrap();
    assert_eq!(
        count_bam_path(bam_path, FilterSpec::new(), 4, Some(Arc::clone(&pool))).unwrap(),
        total_expected
    );

    let filt_expected: u64 = String::from_utf8(
        Command::new("samtools")
            .args(["view", "-c", "-F", "4", "-q", "20"])
            .arg(bam_path)
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap()
    .trim()
    .parse()
    .unwrap();
    let filt = FilterSpec::new()
        .with_exclude_flags(BAM_FUNMAP)
        .with_min_mapq(20);
    assert_eq!(
        count_bam_path(bam_path, filt, 4, Some(Arc::clone(&pool))).unwrap(),
        filt_expected
    );

    // 4. Verify BamReader streaming + FilterSpec matches filtered count and per-contig BAI counts.
    let mut reader = BamReader::open(bam_path, 2, filt, Some(Arc::clone(&pool))).unwrap();
    let mut streamed = 0u64;
    let mut seen_per_tid: HashMap<i32, u64> = HashMap::new();
    reader
        .for_each_filtered(|rec: BamRecordView<'_>| {
            assert!(!rec.is_unmapped());
            assert!(rec.mapq() >= 20);
            assert!(!rec.read_name().is_empty());
            assert!(rec.reference_end() >= rec.pos());
            *seen_per_tid.entry(rec.ref_id()).or_default() += 1;
            streamed += 1;
            Ok(())
        })
        .unwrap();
    drop(reader);
    assert_eq!(streamed, filt_expected);
    assert_eq!(pool.current_reserved_bytes(), 0);

    // 5. Verify BAI contig chunk seeking returns every mapped record on contig 0.
    let c0_chunks = bai.contig_chunks(0);
    if !c0_chunks.is_empty() {
        let mut r2 = BamReader::open(bam_path, 1, FilterSpec::new(), None).unwrap();
        let mut c0_mapped = 0u64;
        for chunk in c0_chunks {
            r2.seek_virtual_range(chunk.start_vpos(), Some(chunk.end_vpos))
                .unwrap();
            r2.for_each_filtered(|rec| {
                if rec.ref_id() == 0 && !rec.is_unmapped() {
                    c0_mapped += 1;
                }
                Ok(())
            })
            .unwrap();
        }
        assert_eq!(c0_mapped, bai.ref_stats(0).unwrap().mapped);
    }
}

#[test]
fn synthetic_multicontig_bam_matches_samtools_and_preserves_aux_tags() {
    let dir = std::env::temp_dir().join(format!("kairyu_bam_synth_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let bam_path = dir.join("synthetic.bam");

    let header_text =
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n@SQ\tSN:chr2\tLN:30000\n@RG\tID:rg1\tSM:S1\n";
    let refs = [("chr1", 50_000u32), ("chr2", 30_000u32)];
    let mut raw_stream = encode_bam_header_bytes(header_text, &refs);

    let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let cigar = [(seq.len() as u32) << 4];

    let mut aux_tagged = Vec::new();
    aux_tagged.extend_from_slice(b"RGZrg1\0");
    aux_tagged.extend_from_slice(b"HPi");
    aux_tagged.extend_from_slice(&1i32.to_le_bytes());
    aux_tagged.extend_from_slice(b"PSi");
    aux_tagged.extend_from_slice(&1000i32.to_le_bytes());
    aux_tagged.extend_from_slice(b"NM");
    aux_tagged.push(b'C');
    aux_tagged.push(2u8);

    // Emit coordinate-sorted diverse flag combinations across chr1, chr2, and unplaced.
    let flag_cases: [(i32, i32, u8, u16, i32, i32); 10] = [
        (0, 100, 60, BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1, 0, 250),
        (0, 250, 60, BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREVERSE | BAM_FREAD2, 0, 100),
        (0, 500, 40, BAM_FPAIRED | BAM_FMUNMAP | BAM_FREAD1, 0, 500),
        (0, 500, 0, BAM_FPAIRED | BAM_FUNMAP | BAM_FREAD2, 0, 500),
        (0, 700, 50, BAM_FPAIRED | BAM_FREAD1 | BAM_FDUP, 1, 900),
        (0, 800, 3, BAM_FPAIRED | BAM_FREAD1, 1, 1000),
        (0, 900, 30, BAM_FSECONDARY, -1, -1),
        (0, 950, 25, BAM_FSUPPLEMENTARY, -1, -1),
        (1, 900, 55, BAM_FPAIRED | BAM_FREAD2 | BAM_FQCFAIL, 0, 700),
        (-1, -1, 0, BAM_FUNMAP, -1, -1),
    ];

    for rep in 0..40usize {
        for (idx, &(tid, pos, mapq, flag, mtid, mpos)) in flag_cases.iter().enumerate() {
            if tid < 0 && rep > 0 {
                continue;
            }
            let p = if pos >= 0 { pos + (rep as i32) * 1000 } else { -1 };
            let mp = if mpos >= 0 { mpos + (rep as i32) * 1000 } else { -1 };
            let qname = format!("r_{rep}_{idx}");
            let rec_cigar: &[u32] = if (flag & BAM_FUNMAP) != 0 { &[] } else { &cigar };
            let rec = make_bam_record(
                tid,
                p,
                mapq,
                flag,
                mtid,
                mp,
                0,
                qname.as_bytes(),
                rec_cigar,
                seq,
                &aux_tagged,
            );
            raw_stream.extend_from_slice(&(rec.len() as u32).to_le_bytes());
            raw_stream.extend_from_slice(&rec);
        }
    }

    // Re-sort by (tid unsigned, pos) using samtools if available, or write directly in valid order.
    // Our loop emits chr1 interleaved with chr2 across reps, so emit sorted directly:
    let mut sorted_records: Vec<(u32, i32, Vec<u8>)> = Vec::new();
    for rep in 0..40usize {
        for (idx, &(tid, pos, mapq, flag, mtid, mpos)) in flag_cases.iter().enumerate() {
            let p = if pos >= 0 { pos + (rep as i32) * 1000 } else { -1 };
            let mp = if mpos >= 0 { mpos + (rep as i32) * 1000 } else { -1 };
            let qname = format!("r_{rep}_{idx}");
            let rec_cigar: &[u32] = if (flag & BAM_FUNMAP) != 0 { &[] } else { &cigar };
            let rec = make_bam_record(
                tid,
                p,
                mapq,
                flag,
                mtid,
                mp,
                0,
                qname.as_bytes(),
                rec_cigar,
                seq,
                &aux_tagged,
            );
            sorted_records.push((tid as u32, p, rec));
        }
    }
    sorted_records.sort_by_key(|&(tid_u, pos, _)| (tid_u, pos));

    let mut clean_stream = encode_bam_header_bytes(header_text, &refs);
    for (_, _, rec) in &sorted_records {
        clean_stream.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        clean_stream.extend_from_slice(rec);
    }
    let _ = raw_stream;

    let file = std::fs::File::create(&bam_path).unwrap();
    let mut writer = BgzfWriter::new(file, 4, 4, None, None);
    writer.write_all(&clean_stream).unwrap();
    writer.finish().unwrap();

    // Verify aux tags round-trip cleanly via BamReader.
    let mut reader = BamReader::open(
        &bam_path,
        2,
        FilterSpec::new().with_exclude_flags(BAM_FUNMAP).with_min_mapq(50),
        None,
    )
    .unwrap();
    let mut checked = 0usize;
    reader
        .for_each_filtered(|rec| {
            assert_eq!(rec.aux_tag(*b"HP"), Some(AuxValue::Int(1)));
            assert_eq!(rec.aux_tag(*b"PS"), Some(AuxValue::Int(1000)));
            assert_eq!(rec.aux_tag(*b"NM"), Some(AuxValue::Int(2)));
            assert_eq!(rec.aux_tag(*b"RG").and_then(|v| v.as_str()), Some("rg1"));
            checked += 1;
            Ok(())
        })
        .unwrap();
    assert!(checked > 0);

    if samtools_available() {
        let status = Command::new("samtools")
            .args(["index"])
            .arg(&bam_path)
            .status()
            .unwrap();
        assert!(status.success());
        verify_bam_against_samtools(&bam_path);
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fixture_aligned_4c_matches_samtools_zero_diff() {
    let Ok(dir_str) = std::env::var("KAIRYU_FIXTURES_DIR") else {
        return;
    };
    let bam_path = PathBuf::from(dir_str).join("aligned_4c.bam");
    assert!(
        bam_path.is_file(),
        "KAIRYU_FIXTURES_DIR set, but {} is missing",
        bam_path.display()
    );
    assert!(
        samtools_available(),
        "samtools must be on PATH when verifying KAIRYU_FIXTURES_DIR fixtures"
    );
    verify_bam_against_samtools(&bam_path);
}
