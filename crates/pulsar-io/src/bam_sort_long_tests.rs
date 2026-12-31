use std::io;
use std::path::Path;
use std::process::Command;

use pulsar_core::aligner_long::LongReadAlignment;
use pulsar_core::aligner_long_cigar::encode_cigar_op;
use pulsar_core::splicing::{AlignedSpan, HaplotypeTag};

use super::*;
use crate::bai::bai_path;
use crate::fasta::FastaContig;

fn test_contigs() -> Vec<FastaContig> {
    ["chr1", "chr2"]
        .map(|name| FastaContig {
            name: name.to_owned(),
            seq: b"ACGT".repeat(100_000),
        })
        .to_vec()
}

fn edge_alignments() -> (LongReadAlignment, LongReadAlignment, LongReadAlignment) {
    let primary_fusion = LongReadAlignment {
        chrom_id: 1,
        start: 50_000,
        end: 50_040,
        mapq: 60,
        nm: 500,          // > u8::MAX (255)
        dp_score: 90_000, // > i16::MAX (32767)
        cigar: vec![encode_cigar_op(40, 0)],
        spans: vec![AlignedSpan::new(50_000, 50_040, 40)],
        haplotype: HaplotypeTag::AltH1,
        phase_set: 50_001,
        ..LongReadAlignment::default()
    };
    let lower_aln = LongReadAlignment {
        chrom_id: 0,
        start: 2_000,
        end: 2_010,
        mapq: 50,
        nm: 1_000,
        dp_score: -50_000, // < i16::MIN
        cigar: vec![encode_cigar_op(10, 0)],
        spans: vec![AlignedSpan::new(2_000, 2_010, 10)],
        ..LongReadAlignment::default()
    };
    // > 65,535 CIGAR operations (66,000 ops: 33,000 x (1M + 1D) -> 33,000 query, 66,000 ref)
    let mut big_cigar = Vec::with_capacity(66_000);
    for _ in 0..33_000 {
        big_cigar.push(encode_cigar_op(1, 0));
        big_cigar.push(encode_cigar_op(1, 2));
    }
    let big_aln = LongReadAlignment {
        chrom_id: 0,
        start: 10_000,
        end: 76_000,
        mapq: 60,
        nm: 33_000,
        dp_score: 40_000,
        cigar: big_cigar,
        spans: vec![AlignedSpan::new(10_000, 76_000, 33_000)],
        ..LongReadAlignment::default()
    };
    (primary_fusion, lower_aln, big_aln)
}

fn write_edge_bam(bam: &Path, contigs: &[FastaContig], spill_bytes: usize) -> io::Result<()> {
    let (primary_fusion, lower_aln, big_aln) = edge_alignments();
    let names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let sa_tag = "SA:Z:chr1,101,-,10S30M,55,3;";
    let mut w =
        LongSortingBamWriter::create(bam, contigs, (Some("@RG\tID:lr1\tSM:s"), None), spill_bytes)
            .map_err(io::Error::other)?
            .with_bai(true);
    let (cids, rg) = (w.contig_ids().clone(), w.rg_id().map(str::to_owned));
    let mut rec = Vec::new();
    let seq40 = b"acgt".repeat(10);
    let k0 = encode_long_primary_record(
        &mut rec,
        ("r_fusion", &seq40, &[b'I'; 40]),
        Some(&primary_fusion),
        (Some(sa_tag), rg.as_deref()),
        0,
    )?;
    w.push_encoded(k0, &rec)?;
    if let Some(ks) = encode_long_supp_record(
        &mut rec,
        ("r_fusion", &primary_fusion, sa_tag),
        (&names, &cids),
        rg.as_deref(),
        0,
    )? {
        w.push_encoded(ks, &rec)?;
    }
    let k1 = encode_long_primary_record(
        &mut rec,
        ("r_lower", b"acgtuACGTU", b"IIIIIIIIII"),
        Some(&lower_aln),
        (None, rg.as_deref()),
        1,
    )?;
    w.push_encoded(k1, &rec)?;
    let (big_seq, big_qual) = (vec![b'a'; 33_000], vec![b'I'; 33_000]);
    let k2 = encode_long_primary_record(
        &mut rec,
        ("r_bigcigar", &big_seq, &big_qual),
        Some(&big_aln),
        (None, rg.as_deref()),
        2,
    )?;
    w.push_encoded(k2, &rec)?;
    let k3 = encode_long_primary_record(
        &mut rec,
        ("r_unmapped", b"acgt", b"IIII"),
        None,
        (None, rg.as_deref()),
        3,
    )?;
    w.push_encoded(k3, &rec)?;
    w.finish().map(drop)
}

fn assert_samtools_lr_edge(bam_p: &Path) -> io::Result<()> {
    if Command::new("samtools").arg("--version").output().is_err() {
        return Ok(());
    }
    assert!(
        Command::new("samtools")
            .args(["quickcheck"])
            .arg(bam_p)
            .status()?
            .success()
    );
    let out = Command::new("samtools")
        .args(["view"])
        .arg(bam_p)
        .output()?;
    assert!(out.status.success());
    let sam = String::from_utf8_lossy(&out.stdout);
    let lines: Vec<&str> = sam.lines().collect();
    assert_eq!(lines.len(), 5, "{sam}");
    // Strict coordinate order: 0x800 on chr1:101 FIRST, then chr1:2001, chr1:10001, chr2:50001, unmapped
    let supp = "r_fusion\t2064\tchr1\t101\t55\t10S30M\t*\t0\t0\t*\t*\tNM:i:3\tSA:Z:chr2,50001,+,40M,60,500;";
    assert!(lines[0].starts_with(supp));
    assert!(lines[1].starts_with("r_lower\t0\tchr1\t2001\t50\t10M\t*\t0\t0\tACGTTACGTT\t"));
    assert!(lines[1].contains("NM:i:1000") && lines[1].contains("AS:i:-50000"));
    assert!(lines[2].starts_with("r_bigcigar\t0\tchr1\t10001\t60\t1M1D1M1D"));
    assert!(lines[2].contains("NM:i:33000") && lines[2].contains("AS:i:40000"));
    assert!(!lines[2].contains("CG:B"), "htslib unpacks CG:B,I");
    assert!(lines[3].starts_with("r_fusion\t0\tchr2\t50001\t60\t40M\t*\t0\t0\tACGTACGT"));
    assert!(lines[3].contains("NM:i:500") && lines[3].contains("AS:i:90000"));
    assert!(lines[4].starts_with("r_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t"));
    for (reg, expect) in [
        ("chr1:50-200", "r_fusion\t2064"),
        ("chr1:70000-75000", "r_bigcigar"),
        ("chr2:49000-51000", "r_fusion\t0"),
    ] {
        let v = Command::new("samtools")
            .args(["view"])
            .arg(bam_p)
            .arg(reg)
            .output()?;
        assert!(v.status.success() && String::from_utf8_lossy(&v.stdout).contains(expect));
    }
    Ok(())
}

/// Verify all 4 LR BAM edge cases: >65,535 CIGAR ops (`CG:B,I`), lowercase SEQ (`acgt` -> `ACGT`),
/// wide `NM`/`AS` tags (`> u8::MAX` / `> i16::MAX` & negative), and `0x800` supplementary records
/// sorted strictly in `SO:coordinate` order across spilled runs and `.bai`.
#[test]
fn lr_bam_handles_long_cigar_lowercase_wide_tags_and_0x800_coordinate_order() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_lrbam_edge_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let contigs = test_contigs();
    let (mut bams, mut bai_list) = (Vec::new(), Vec::new());
    for spill_bytes in [8_192usize, DEFAULT_LONG_SPILL_BYTES] {
        let bam = dir.join(format!("lr_{spill_bytes}.bam"));
        write_edge_bam(&bam, &contigs, spill_bytes)?;
        bams.push(std::fs::read(&bam)?);
        bai_list.push(std::fs::read(bai_path(&bam))?);
    }
    assert_eq!(bams[0], bams[1], "spilled vs in-memory LR BAM must match");
    assert_eq!(
        bai_list[0], bai_list[1],
        "spilled vs in-memory LR BAI must match"
    );
    assert_samtools_lr_edge(&dir.join("lr_8192.bam"))?;
    std::fs::remove_dir_all(&dir)
}

/// Regression test for `SAMv1` §4.2.2: `0x800` / `l_seq == 0` record with `> 65,535` CIGAR ops
/// must emit 2-op `0S<reflen>N` dummy CIGAR + `CG:B,I` so `htslib` unpacks the real CIGAR.
#[test]
fn lr_bam_supp_long_cigar_unpacks_cleanly_with_empty_seq() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("pulsar_lrbam_suppcg_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let contigs = test_contigs();
    let names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let primary = LongReadAlignment {
        chrom_id: 1,
        start: 50_000,
        end: 50_040,
        mapq: 60,
        cigar: vec![encode_cigar_op(40, 0)],
        spans: vec![AlignedSpan::new(50_000, 50_040, 40)],
        ..LongReadAlignment::default()
    };
    let big_cig_str = "1M1D".repeat(33_000); // 66,000 CIGAR ops, 66,000 ref bp
    let sa_tag = format!("SA:Z:chr1,1001,+,{big_cig_str},55,0;");
    let bam = dir.join("supp_cg.bam");
    let mut w =
        LongSortingBamWriter::create(&bam, &contigs, (None, None), DEFAULT_LONG_SPILL_BYTES)
            .map_err(io::Error::other)?
            .with_bai(true);
    let cids = w.contig_ids().clone();
    let mut rec = Vec::new();
    let ks = encode_long_supp_record(
        &mut rec,
        ("r_suppcg", &primary, &sa_tag),
        (&names, &cids),
        None,
        0,
    )?
    .expect("valid supplementary record");
    w.push_encoded(ks, &rec)?;
    w.finish()?;
    if Command::new("samtools").arg("--version").output().is_ok() {
        assert!(
            Command::new("samtools")
                .args(["quickcheck"])
                .arg(&bam)
                .status()?
                .success()
        );
        let out = Command::new("samtools").args(["view"]).arg(&bam).output()?;
        assert!(out.status.success());
        let line = String::from_utf8_lossy(&out.stdout);
        assert!(
            line.starts_with("r_suppcg\t2048\tchr1\t1001\t55\t1M1D1M1D"),
            "{line}"
        );
        assert!(line.contains(&big_cig_str), "full 66,000-op CIGAR restored");
        assert!(!line.contains("CG:B"), "htslib consumed CG:B,I cleanly");
        let reg = Command::new("samtools")
            .args(["view"])
            .arg(&bam)
            .arg("chr1:60000-65000")
            .output()?;
        assert!(reg.status.success() && String::from_utf8_lossy(&reg.stdout).contains("r_suppcg"));
    }
    std::fs::remove_dir_all(&dir)
}
