//! The pipelined short-read stream end to end on a tiny spliced fixture: every output (SAM, BAM,
//! CRAM, FRASER, counts, `bedGraph`, exon counts, IR, `DoG`, QC, VCF) is identical at 1, 3 and 16
//! threads across more than one 16,384-pair chunk; single-end reads stream too; a FASTQ error in
//! the second chunk fails the run without leaving a BAM, its partial file or its spill directory.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use pulsar_core::config::CallPreset;
use pulsar_core::index::rayon::ThreadPoolBuilder;
use pulsar_core::short_vcf::ShortVcfConfig;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, run_custom_genome_benchmark};
use pulsar_eval::short_align::run_custom_genome_benchmark_with_vcf_config;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const PAIRS: usize = 17_000; // two stream chunks
const EXONS: [(usize, usize); 3] = [(1_000, 2_400), (5_000, 6_200), (8_000, 9_500)];
const OUTS: [&str; 11] = [
    "x.sam",
    "x.bam",
    "x.cram",
    "f.tsv",
    "c.tsv",
    "b.bedgraph",
    "e.tsv",
    "ir.tsv",
    "dog.tsv",
    "qc.json",
    "v.vcf",
];

fn rc(s: &[u8]) -> Vec<u8> {
    let comp = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    s.iter().rev().map(comp).collect()
}

/// Reference, GTF (one 3-exon transcript) and `PAIRS` 2x100 pairs: spliced from the transcript,
/// a few intronic, each with a ~1 % error; `bad_at` renames that R2 so its mate IDs mismatch.
fn fixture(tag: &str, bad_at: Option<usize>) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("pulsar_stream_{tag}_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let mut rng = ChaCha8Rng::seed_from_u64(0x5EED);
    let genome: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let tx: Vec<u8> = EXONS
        .iter()
        .flat_map(|&(a, b)| genome[a..b].to_vec())
        .collect();
    let mut gtf = String::new();
    for (k, &(a, b)) in EXONS.iter().enumerate() {
        let _ = writeln!(
            gtf,
            "c1\tt\texon\t{}\t{b}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"{}\";",
            a + 1,
            k + 1
        );
    }
    let (mut r1, mut r2) = (String::new(), String::new());
    let qual = "I".repeat(100);
    for i in 0..PAIRS {
        let src = if i % 10 == 0 {
            &genome[2_400..5_000]
        } else {
            &tx[..]
        };
        let at = rng.gen_range(0..src.len() - 300);
        let mut frag = src[at..at + 300].to_vec();
        let err = rng.gen_range(0..300);
        frag[err] = b"ACGT"[rng.gen_range(0..4)];
        let name2 = if Some(i) == bad_at {
            "zz".to_owned()
        } else {
            format!("p{i}")
        };
        let (a, b) = (&frag[..100], rc(&frag[200..]));
        let _ = writeln!(r1, "@p{i}/1\n{}\n+\n{qual}", String::from_utf8_lossy(a));
        let _ = writeln!(r2, "@{name2}/2\n{}\n+\n{qual}", String::from_utf8_lossy(&b));
    }
    let fa = format!(">c1\n{}\n", String::from_utf8_lossy(&genome));
    for (f, text) in [("ref.fa", fa), ("g.gtf", gtf), ("r1.fq", r1), ("r2.fq", r2)] {
        let _ = std::fs::write(dir.join(f), text);
    }
    dir
}

fn spec_for(dir: &Path, out: &Path) -> CustomGenomeBenchSpec {
    let o = |f: &str| Some(out.join(f));
    CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        gtf: Some(dir.join("g.gtf")),
        fastq_pairs: vec![(dir.join("r1.fq"), dir.join("r2.fq"))],
        out_sam: o("x.sam"),
        out_bam: o("x.bam"),
        out_cram: o("x.cram"),
        out_fraser: o("f.tsv"),
        out_counts: o("c.tsv"),
        out_bedgraph: o("b.bedgraph"),
        out_exon_counts: o("e.tsv"),
        out_ir: o("ir.tsv"),
        out_dog: o("dog.tsv"),
        out_qc: o("qc.json"),
        out_vcf: o("v.vcf"),
        ..CustomGenomeBenchSpec::default()
    }
}

fn run_in_pool(spec: &CustomGenomeBenchSpec, threads: usize) -> bool {
    let pool = ThreadPoolBuilder::new().num_threads(threads).build();
    pool.is_ok_and(|p| p.install(|| run_custom_genome_benchmark(spec).is_ok()))
}

fn outputs(out: &Path) -> Vec<Vec<u8>> {
    OUTS.iter()
        .map(|f| std::fs::read(out.join(f)).unwrap_or_default())
        .collect()
}

#[test]
fn every_output_is_identical_at_1_3_and_16_threads() {
    let dir = fixture("threads", None);
    let mut all = Vec::new();
    for t in [1, 3, 16] {
        let out = dir.join(format!("t{t}"));
        let _ = std::fs::create_dir_all(&out);
        assert!(run_in_pool(&spec_for(&dir, &out), t), "{t} threads");
        all.push(outputs(&out));
    }
    for (f, bytes) in OUTS.iter().zip(&all[0]) {
        assert!(!bytes.is_empty(), "{f} written");
    }
    let sam = String::from_utf8_lossy(&all[0][0]);
    assert!(
        sam.lines()
            .any(|l| l.split('\t').nth(5).is_some_and(|c| c.contains('N'))),
        "spliced records"
    );
    assert_eq!(all[1], all[0], "3 vs 1 threads");
    assert_eq!(all[2], all[0], "16 vs 1 threads");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn single_end_reads_stream_to_sam_and_bam() {
    let dir = fixture("single", None);
    let spec = CustomGenomeBenchSpec {
        fastq_pairs: Vec::new(),
        fastq_singles: vec![dir.join("r1.fq")],
        out_cram: None,
        out_vcf: None,
        ..spec_for(&dir, &dir)
    };
    assert!(run_in_pool(&spec, 3));
    let sam = std::fs::read_to_string(dir.join("x.sam")).unwrap_or_default();
    assert_eq!(sam.lines().filter(|l| !l.starts_with('@')).count(), PAIRS);
    assert!(std::fs::metadata(dir.join("x.bam")).is_ok_and(|m| m.len() > 1_000));
    assert!(!dir.join("x.bam.bai").exists(), "no .bai without write_bai");
    let bai_spec = CustomGenomeBenchSpec {
        write_bai: true,
        out_sam: None,
        out_fraser: None,
        out_counts: None,
        out_bedgraph: None,
        out_exon_counts: None,
        out_ir: None,
        out_dog: None,
        out_qc: None,
        ..spec
    };
    assert!(run_in_pool(&bai_spec, 3));
    assert!(std::fs::metadata(dir.join("x.bam.bai")).is_ok_and(|m| m.len() > 32));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_fastq_error_in_the_second_chunk_leaves_no_bam_partial_or_spill_dir() {
    let dir = fixture("error", Some(16_500));
    assert!(
        !run_in_pool(&spec_for(&dir, &dir), 3),
        "mismatched mate IDs fail"
    );
    let names: Vec<String> = std::fs::read_dir(&dir)
        .map(|d| {
            d.flatten()
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    assert!(
        !names.iter().any(|n| n.starts_with("x.bam")),
        "no BAM, .partial or .pulsar-sort.* left: {names:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn two_pass_rejects_a_non_regular_fastq_and_runs_on_files() {
    let dir = fixture("twopass", None);
    let base = CustomGenomeBenchSpec {
        two_pass: true,
        out_cram: None,
        out_vcf: None,
        ..spec_for(&dir, &dir)
    };
    let pipe = CustomGenomeBenchSpec {
        fastq_pairs: vec![("/dev/null".into(), "/dev/null".into())],
        ..base.clone()
    };
    assert!(!run_in_pool(&pipe, 3), "a device cannot be read twice");
    assert!(run_in_pool(&base, 3));
    assert!(std::fs::metadata(dir.join("x.bam")).is_ok_and(|m| m.len() > 1_000));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn sensitive_vcf_config_recovers_low_depth_snp_identically_across_threads() {
    let dir = std::env::temp_dir().join(format!("pulsar_sr_vcf_cfg_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let mut rng = ChaCha8Rng::seed_from_u64(0x5CF0);
    let genome: Vec<u8> = (0..4_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let alt = if genome[2_000] == b'A' { b'G' } else { b'A' };
    let mut fq = String::new();
    let q = "I".repeat(100);
    for i in 0..5usize {
        let mut r = genome[1_950..2_050].to_vec();
        if i < 3 {
            r[50] = alt;
        }
        let _ = writeln!(fq, "@r{i}\n{}\n+\n{q}", String::from_utf8_lossy(&r));
    }
    let _ = std::fs::write(
        dir.join("ref.fa"),
        format!(">c1\n{}\n", String::from_utf8_lossy(&genome)),
    );
    let _ = std::fs::write(dir.join("r.fq"), fq);
    let run_vcf = |tag: &str, cfg: &ShortVcfConfig, threads: usize| -> String {
        let out_vcf = dir.join(format!("{tag}_{threads}.vcf"));
        let spec = CustomGenomeBenchSpec {
            fasta: dir.join("ref.fa"),
            fastq_singles: vec![dir.join("r.fq")],
            out_vcf: Some(out_vcf.clone()),
            ..CustomGenomeBenchSpec::default()
        };
        let pool = ThreadPoolBuilder::new().num_threads(threads).build();
        assert!(pool.is_ok_and(|p| {
            p.install(|| run_custom_genome_benchmark_with_vcf_config(&spec, cfg).is_ok())
        }));
        std::fs::read_to_string(&out_vcf).unwrap_or_default()
    };
    let dflt = run_vcf("dflt", &ShortVcfConfig::default(), 4);
    assert!(
        !dflt.lines().any(|l| !l.starts_with('#')),
        "default filters DP=5: {dflt}"
    );
    let sens = ShortVcfConfig::from(CallPreset::Sensitive);
    let s1 = run_vcf("sens", &sens, 1);
    let s4 = run_vcf("sens", &sens, 4);
    assert_eq!(s1, s4, "1T == 4T determinism");
    assert!(
        s1.lines()
            .any(|l| l.starts_with("c1\t2001\t") && l.contains("\tPASS\t")),
        "Sensitive recovers DP=5 SNP: {s1}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
