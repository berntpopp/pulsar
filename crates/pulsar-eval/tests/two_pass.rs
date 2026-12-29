//! Two-pass alignment: a read streamed before its novel junction is learned gets it in pass 2,
//! and two-pass output is identical across thread counts.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use pulsar_core::index::rayon::ThreadPoolBuilder;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, run_custom_genome_benchmark};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const DONOR: usize = 2_400; // novel junction: exon A end -> unannotated exon start
const ACCEPTOR: usize = 5_000;
const FILLERS: usize = 16_400; // > one 16,384-read chunk, so the support reads stream in later

fn reference() -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2_9A55);
    let mut s: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // Unambiguous breakpoints (no tie shift): exon `CCCC|GTAA` intron `TTAG|CCCC` exon.
    s[DONOR - 4..DONOR].copy_from_slice(b"CCCC");
    s[DONOR..DONOR + 4].copy_from_slice(b"GTAA");
    s[ACCEPTOR - 4..ACCEPTOR].copy_from_slice(b"TTAG");
    s[ACCEPTOR..ACCEPTOR + 4].copy_from_slice(b"CCCC");
    s
}

/// `short` (6-bp overhang) first, then fillers, then long-anchor reads that teach the junction.
fn reads(s: &[u8]) -> String {
    let spliced =
        |left: usize| [&s[DONOR - left..DONOR], &s[ACCEPTOR..ACCEPTOR + 100 - left]].concat();
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let mut recs = vec![("short".to_owned(), spliced(94))];
    for i in 0..FILLERS {
        let p = rng.gen_range(6_000..11_800);
        recs.push((format!("fill{i}"), s[p..p + 100].to_vec()));
    }
    for left in (40..=50).step_by(2) {
        recs.push((format!("support{left}"), spliced(left)));
    }
    let q = "I".repeat(100);
    let mut fq = String::new();
    for (n, r) in &recs {
        let _ = writeln!(fq, "@{n}\n{}\n+\n{q}", String::from_utf8_lossy(r));
    }
    fq
}

fn run(dir: &Path, two_pass: bool, threads: usize) -> String {
    let out_sam = dir.join(format!("out_{two_pass}_{threads}.sam"));
    let spec = CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        fastq_singles: vec![dir.join("r.fq")],
        out_sam: Some(out_sam.clone()),
        two_pass,
        ..CustomGenomeBenchSpec::default()
    };
    let pool = ThreadPoolBuilder::new().num_threads(threads).build();
    let ok = pool.is_ok_and(|p| p.install(|| run_custom_genome_benchmark(&spec).is_ok()));
    assert!(ok, "alignment failed");
    std::fs::read_to_string(&out_sam).unwrap_or_default()
}

fn cigar_of<'a>(sam: &'a str, name: &str) -> Option<&'a str> {
    sam.lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[0] == name)
        .and_then(|f| f.get(5).copied())
}

fn fixture_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("pulsar_two_pass_{tag}_{}", std::process::id()));
    let s = reference();
    let _ = std::fs::create_dir_all(&dir);
    let _ = std::fs::write(
        dir.join("ref.fa"),
        format!(">c1\n{}\n", String::from_utf8_lossy(&s)),
    );
    let _ = std::fs::write(dir.join("r.fq"), reads(&s));
    dir
}

#[test]
fn early_short_overhang_read_gets_the_learned_junction_only_in_pass_two() {
    let dir = fixture_dir("pass");
    let one = run(&dir, false, 4);
    let two = run(&dir, true, 4);
    let intron = format!("{}N", ACCEPTOR - DONOR);
    assert!(cigar_of(&one, "support40").is_some_and(|c| c.contains(&intron)));
    // One pass: the junction is learned after `short` was written, so it cannot use it.
    assert!(cigar_of(&one, "short").is_some_and(|c| !c.contains('N')));
    assert_eq!(cigar_of(&two, "short"), Some(&*format!("94M{intron}6M")));
    // Two-pass output does not depend on the thread count.
    assert_eq!(run(&dir, true, 1), two);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Two-pass x moved BAM chunks: pass 2 moves each chunk into the in-memory BAM buffer after the
/// SAM write, so adding `--out-bam` must not change the SAM, and the BAM gets every record.
#[test]
fn two_pass_with_bam_buffer_keeps_sam_identical() {
    let dir = fixture_dir("bam");
    let sam_only = run(&dir, true, 4);
    let (sam_path, bam_path) = (dir.join("both.sam"), dir.join("both.bam"));
    let spec = CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        fastq_singles: vec![dir.join("r.fq")],
        out_sam: Some(sam_path.clone()),
        out_bam: Some(bam_path.clone()),
        two_pass: true,
        ..CustomGenomeBenchSpec::default()
    };
    let pool = ThreadPoolBuilder::new().num_threads(4).build();
    assert!(pool.is_ok_and(|p| p.install(|| run_custom_genome_benchmark(&spec).is_ok())));
    assert_eq!(
        std::fs::read_to_string(&sam_path).unwrap_or_default(),
        sam_only
    );
    let bam_len = std::fs::metadata(&bam_path).map_or(0, |m| m.len());
    assert!(
        bam_len > 100_000,
        "BAM holds the {FILLERS} filler records ({bam_len} B)"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// `pulsar bench --out-bam --out-cram`: the CRAM buffer copies each chunk before the BAM writer
/// moves it, so adding `--out-cram` must not change the BAM, and the CRAM gets every read too.
#[test]
fn bam_and_cram_together_both_get_every_read() {
    let dir = fixture_dir("bam_cram");
    let one = |bam: &str, cram: Option<&str>| {
        let spec = CustomGenomeBenchSpec {
            fasta: dir.join("ref.fa"),
            fastq_singles: vec![dir.join("r.fq")],
            out_bam: Some(dir.join(bam)),
            out_cram: cram.map(|c| dir.join(c)),
            ..CustomGenomeBenchSpec::default()
        };
        let pool = ThreadPoolBuilder::new().num_threads(4).build();
        assert!(pool.is_ok_and(|p| p.install(|| run_custom_genome_benchmark(&spec).is_ok())));
        std::fs::read(dir.join(bam)).unwrap_or_default()
    };
    let bam_only = one("only.bam", None);
    assert!(
        bam_only.len() > 100_000,
        "BAM holds the {FILLERS} filler reads"
    );
    assert_eq!(one("both.bam", Some("both.cram")), bam_only);
    let contigs = [pulsar_io::fasta::FastaContig {
        name: "c1".to_owned(),
        seq: reference(),
    }];
    let cram = pulsar_io::cram::read_cram_to_observations(&dir.join("both.cram"), &contigs);
    let _ = std::fs::remove_dir_all(&dir);
    let n = cram.map_or(0, |c| c.primary_records);
    assert!(n > FILLERS, "CRAM holds every read ({n} primary records)");
}

/// #349: pass 1 drains a pipe (`<(zcat ..)` = `/dev/fd/N`), so pass 2 would see 0 reads and
/// still exit Ok; two-pass must reject non-regular inputs up front instead.
#[test]
fn two_pass_rejects_a_pipe_input_instead_of_writing_zero_records() {
    use std::os::fd::AsRawFd;
    use std::process::{Command, Stdio};
    let dir = fixture_dir("pipe");
    let mut cat = Command::new("cat")
        .arg(dir.join("r.fq"))
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn cat");
    let fd = cat.stdout.as_ref().map_or(-1, AsRawFd::as_raw_fd);
    let out_sam = dir.join("pipe.sam");
    let spec = CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        fastq_singles: vec![PathBuf::from(format!("/dev/fd/{fd}"))],
        out_sam: Some(out_sam.clone()),
        two_pass: true,
        ..CustomGenomeBenchSpec::default()
    };
    let res = run_custom_genome_benchmark(&spec);
    // A named FIFO is rejected up front too (pass 2 would otherwise block forever on it).
    let fifo = dir.join("r.fifo");
    let made = Command::new("mkfifo").arg(&fifo).status();
    assert!(made.expect("run mkfifo").success());
    let fifo_spec = CustomGenomeBenchSpec {
        fastq_singles: vec![fifo],
        ..spec.clone()
    };
    assert!(run_custom_genome_benchmark(&fifo_spec).is_err());
    let _ = cat.kill();
    let _ = cat.wait();
    let n = std::fs::read_to_string(&out_sam)
        .unwrap_or_default()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .count();
    let _ = std::fs::remove_dir_all(&dir);
    let err = res.err().map(|e| e.to_string()).unwrap_or_default();
    assert!(
        err.contains("--two-pass"),
        "two-pass on a pipe returned {n} SAM records, error: {err:?}"
    );
}

#[test]
fn two_pass_respects_align_config_min_learn_fragments() {
    let dir = fixture_dir("min_learn");
    let out_sam = dir.join("strict_learn.sam");
    let mut spec = CustomGenomeBenchSpec {
        fasta: dir.join("ref.fa"),
        fastq_singles: vec![dir.join("r.fq")],
        out_sam: Some(out_sam.clone()),
        two_pass: true,
        ..CustomGenomeBenchSpec::default()
    };
    spec.align_cfg.min_learn_fragments = 10; // fixture has 6 support reads
    let pool = ThreadPoolBuilder::new().num_threads(4).build();
    assert!(pool.is_ok_and(|p| p.install(|| run_custom_genome_benchmark(&spec).is_ok())));
    let sam = std::fs::read_to_string(&out_sam).unwrap_or_default();
    assert!(
        cigar_of(&sam, "short").is_some_and(|c| !c.contains('N')),
        "6 support reads must not learn when min_learn_fragments=10"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
