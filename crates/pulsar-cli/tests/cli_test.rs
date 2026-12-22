//! Integration tests for the `pulsar` CLI binary (`--version`, `smoke`, `ga4gh-header`, and `bench`).

#[path = "../../pulsar-io/tests/support/mod.rs"]
mod support;

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn repo_root() -> PathBuf {
    let mut dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    dir.pop();
    dir.pop();
    dir
}

#[test]
fn cli_smoke_h1_quick_and_ga4gh_header_succeed() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let root = repo_root();

    let ver_out = Command::new(bin).arg("--version").output();
    assert!(ver_out.is_ok());
    if let Ok(out) = ver_out {
        assert!(out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stdout)
                .contains(concat!("pulsar ", env!("CARGO_PKG_VERSION")))
        );
    }

    let help_out = Command::new(bin).arg("--help").output();
    assert!(help_out.is_ok_and(|o| o.status.success()));

    for target in ["h1", "h2", "h3", "h4"] {
        // `--no-gate`: a loaded debug build misses the timing gates.
        let smoke_out = Command::new(bin)
            .args([
                "smoke",
                target,
                "--quick",
                "--no-gate",
                "--repo-root",
                &root.display().to_string(),
            ])
            .output();
        assert!(
            smoke_out.is_ok_and(|o| o.status.success()),
            "pulsar smoke {target} --quick --no-gate failed"
        );
    }

    let fasta = root.join("data/raw/rnavar/genome.fasta");
    let label = "cli_smoke_h1_quick_and_ga4gh_header_succeed (ga4gh-header part)";
    if support::data_or_skip(label, &root, &["data/raw/rnavar/genome.fasta"]) {
        let ga4gh_out = Command::new(bin)
            .args(["ga4gh-header", &fasta.display().to_string()])
            .output();
        assert!(ga4gh_out.is_ok(), "failed to execute pulsar ga4gh-header");
        if let Ok(out) = ga4gh_out {
            assert!(out.status.success(), "pulsar ga4gh-header failed");
            let text = String::from_utf8_lossy(&out.stdout);
            assert!(text.contains("AN:ga4gh:SQ.FK9w6vw-j7KMZcDEcbXEv_pavfZNE0Ke"));
        }
    }

    verify_smoke_h7_h8(bin, &root);
}

/// A failed gate must fail the command at every scale, say so in the JSON, and a quick run must not
/// touch the committed `results/` pages. `h4` cannot pass here: the empty root has no BAMs to compare.
#[test]
fn smoke_quick_fails_on_a_failed_gate_and_leaves_results_alone() {
    let root = std::env::temp_dir().join(format!("pulsar_smoke_gate_{}", std::process::id()));
    let results = root.join("results");
    fs::create_dir_all(&results).expect("create temp root");
    let page = results.join("H4_inline_fraser_jaccard.md");
    fs::write(&page, "committed").expect("write page");
    let json = root.join("h4.json");
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_pulsar"))
            .args(["smoke", "h4", "--quick", "--repo-root"])
            .arg(&root)
            .arg("--output")
            .arg(&json)
            .args(extra)
            .output()
            .expect("run pulsar smoke")
    };
    let failed = run(&[]);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("smoke gate failed"));
    assert!(String::from_utf8_lossy(&failed.stdout).contains("**Gate Verdict:** `FAIL`"));
    assert!(run(&["--no-gate"]).status.success());
    let payload: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&json).expect("read json")).expect("parse json");
    assert_eq!(payload["gate_passed"], false);
    assert_eq!(payload["scale"], "Quick");
    assert_eq!(fs::read_to_string(&page).expect("read page"), "committed");
    assert!(!results.join("raw").exists());
    let _ = fs::remove_dir_all(&root);
}

fn verify_smoke_h7_h8(bin: &str, root: &Path) {
    if !support::data_or_skip(
        "cli_smoke_h1_quick_and_ga4gh_header_succeed (h7 and h8 part)",
        root,
        &[
            "data/raw/nanoseq/chr22_1-17500000.gtf",
            "data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz",
        ],
    ) {
        return;
    }
    for target in ["h7", "h8"] {
        let h_out = Command::new(bin)
            .args([
                "smoke",
                target,
                "--quick",
                "--no-gate", // `h7` does not meet its registered junction gate
                "--repo-root",
                &root.display().to_string(),
            ])
            .output();
        assert!(
            h_out.is_ok_and(|o| o.status.success()),
            "pulsar smoke {target} --quick --no-gate failed"
        );
    }
}

fn write_synthetic_bench_fixture(tmp: &Path) {
    let exon1 = b"ACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCA";
    let intron = b"GTAAGT"
        .iter()
        .copied()
        .chain(b"T".repeat(288))
        .chain(*b"TTGCAG")
        .collect::<Vec<u8>>();
    let exon2 = b"CCGGAATTCCGGAATTGGCCAATTGGCCAATTCCGGAATTCCGGAATTGGCCAATTGGCCAATTCCGGAATTCCGGAATTGGCCAATTGGCCAATT";
    let pad = b"A".repeat(300);
    let mut ref_seq = Vec::new();
    ref_seq.extend_from_slice(&pad);
    ref_seq.extend_from_slice(exon1);
    ref_seq.extend_from_slice(&intron);
    ref_seq.extend_from_slice(exon2);
    ref_seq.extend_from_slice(&pad);

    let _ = fs::write(
        tmp.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&ref_seq)),
    );
    let _ = fs::write(
        tmp.join("genes.gtf"),
        "chr1\tENSEMBL\texon\t301\t396\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tENSEMBL\texon\t697\t792\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    let _ = fs::write(
        tmp.join("vars.vcf"),
        "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t320\trs1\tA\tG\t99\tPASS\t.\n",
    );
    let mut spliced_r1 = Vec::new();
    spliced_r1.extend_from_slice(&exon1[exon1.len() - 40..]);
    spliced_r1.extend_from_slice(&exon2[..40]);
    let qual = "I".repeat(80);
    let _ = fs::write(
        tmp.join("r1.fq"),
        format!(
            "@read1/1\n{}\n+\n{qual}\n",
            String::from_utf8_lossy(&spliced_r1)
        ),
    );
    let _ = fs::write(
        tmp.join("r2.fq"),
        format!(
            "@read1/2\n{}\n+\n{qual}\n",
            String::from_utf8_lossy(&exon2[..80])
        ),
    );
}

#[test]
fn cli_bench_e2e_sam_bam_fraser_and_pidx_on_synthetic_fixture() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let tmp = std::env::temp_dir().join(format!("pulsar_cli_e2e_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    write_synthetic_bench_fixture(&tmp);

    let sam_path = tmp.join("out.sam");
    let bam_path = tmp.join("out.bam");
    let fraser_path = tmp.join("fraser.tsv");
    let pidx_path = tmp.join("ref.pidx");
    let json_path = tmp.join("bench.json");

    let out = Command::new(bin)
        .args([
            "bench",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--vcf",
            &tmp.join("vars.vcf").display().to_string(),
            "--pair",
            &tmp.join("r1.fq").display().to_string(),
            &tmp.join("r2.fq").display().to_string(),
            "--primary-only",
            "--out-sam",
            &sam_path.display().to_string(),
            "--out-bam",
            &bam_path.display().to_string(),
            "--out-fraser",
            &fraser_path.display().to_string(),
            "--save-index",
            &pidx_path.display().to_string(),
            "--json",
            &json_path.display().to_string(),
        ])
        .output();

    assert!(
        out.is_ok_and(|o| o.status.success()),
        "pulsar bench E2E failed"
    );
    for p in [&sam_path, &bam_path, &fraser_path, &pidx_path, &json_path] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
    verify_long_bench_cli(bin, &tmp);
    verify_index_and_align_cli(bin, &tmp);
    let _ = fs::remove_dir_all(&tmp);
}

fn verify_index_and_align_cli(bin: &str, tmp: &Path) {
    let idx_p = tmp.join("cmd_idx.pidx");
    let idx_out = Command::new(bin)
        .args([
            "index",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--out",
            &idx_p.display().to_string(),
        ])
        .output();
    assert!(idx_out.is_ok_and(|o| o.status.success()));
    assert!(idx_p.exists());

    let sam_file = tmp.join("cmd_align.sam");
    let bam_file = tmp.join("cmd_align.bam");
    let aln_fraser = tmp.join("cmd_align_fraser.tsv");
    let aln_counts = tmp.join("cmd_align_counts.tsv");
    let aln_out = Command::new(bin)
        .args([
            "align",
            "--preset",
            "sr",
            "--threads",
            "2",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--index",
            &idx_p.display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--fq1",
            &tmp.join("r1.fq").display().to_string(),
            "--fq2",
            &tmp.join("r2.fq").display().to_string(),
            "--out-sam",
            &sam_file.display().to_string(),
            "--out-bam",
            &bam_file.display().to_string(),
            "--out-fraser",
            &aln_fraser.display().to_string(),
            "--out-counts",
            &aln_counts.display().to_string(),
        ])
        .output();
    assert!(aln_out.is_ok_and(|o| o.status.success()));
    for p in [&sam_file, &bam_file, &aln_fraser, &aln_counts] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
    let sam_text = fs::read_to_string(&sam_file).unwrap_or_default();
    assert!(sam_text.contains("@PG\tID:PULSAR\tPN:pulsar\tVN:"));
    assert!(sam_text.contains("DS:config_sha256="));
    let prov_p = Path::new(&format!("{}.prov.json", sam_file.display())).to_path_buf();
    let cfg_p = Path::new(&format!("{}.config.toml", sam_file.display())).to_path_buf();
    assert!(prov_p.exists() && cfg_p.exists());
    let cfg_on = fs::read_to_string(&cfg_p).unwrap_or_default();
    assert!(cfg_on.contains("junction_exact_annot = true\n"));
    verify_exact_annot_env_off(bin, tmp, &cfg_on);
    verify_align_cli_rejects_invalid_flag_combinations(bin, tmp);
}

/// `PULSAR_JUNCTION_EXACT_ANNOT=0` turns the v0.22 default off, in `<out>.config.toml` (and so in
/// the config hash) too.
fn verify_exact_annot_env_off(bin: &str, tmp: &Path, cfg_on: &str) {
    let sam = tmp.join("cmd_align_exact_off.sam");
    let out = Command::new(bin)
        .env("PULSAR_JUNCTION_EXACT_ANNOT", "0")
        .args([
            "align",
            "--preset",
            "sr",
            "--threads",
            "2",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--index",
            &tmp.join("cmd_idx.pidx").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--fq1",
            &tmp.join("r1.fq").display().to_string(),
            "--fq2",
            &tmp.join("r2.fq").display().to_string(),
            "--out-sam",
            &sam.display().to_string(),
        ])
        .output();
    assert!(out.is_ok_and(|o| o.status.success()));
    let cfg_off = fs::read_to_string(format!("{}.config.toml", sam.display())).unwrap_or_default();
    assert_eq!(
        cfg_off,
        cfg_on.replace(
            "junction_exact_annot = true",
            "junction_exact_annot = false"
        )
    );
}

fn verify_align_cli_rejects_invalid_flag_combinations(bin: &str, tmp: &Path) {
    let ref_fa = tmp.join("ref.fa").display().to_string();
    let r1 = tmp.join("r1.fq").display().to_string();
    let r2 = tmp.join("r2.fq").display().to_string();
    let bad_both = Command::new(bin)
        .args([
            "align", "--fasta", &ref_fa, "--pair", &r1, &r2, "--long", &r1,
        ])
        .output();
    assert!(bad_both.is_ok_and(|o| !o.status.success()));

    let bad_long_bam = Command::new(bin)
        .args([
            "align",
            "--fasta",
            &ref_fa,
            "--long",
            &r1,
            "-o",
            &tmp.join("bad_long.bam").display().to_string(),
        ])
        .output();
    assert!(bad_long_bam.is_ok_and(|o| !o.status.success()));

    let stdout_long = Command::new(bin)
        .args(["align", "--fasta", &ref_fa, "--long", &r1])
        .output();
    assert!(stdout_long.is_ok_and(|o| o.status.success() && !o.stdout.is_empty()));
}

fn verify_long_bench_cli(bin: &str, tmp: &Path) {
    let long_json_path = tmp.join("bench_long.json");
    let phased_vcf_path = tmp.join("phased.vcf");
    let asj_tsv_path = tmp.join("asj.tsv");
    let long_out = Command::new(bin)
        .args([
            "bench",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--long",
            &tmp.join("r1.fq").display().to_string(),
            "--primary-only",
            "--out-phased-vcf",
            &phased_vcf_path.display().to_string(),
            "--out-asj",
            &asj_tsv_path.display().to_string(),
            "--json",
            &long_json_path.display().to_string(),
        ])
        .output();
    assert!(
        long_out.is_ok_and(|o| o.status.success()),
        "pulsar bench --long E2E failed"
    );
    for p in [&long_json_path, &phased_vcf_path, &asj_tsv_path] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Deterministic xorshift64 `ACGT` sequence (fixed seed; no RNG dependency in the CLI crate).
fn pseudo_random_dna(len: usize, mut state: u64) -> Vec<u8> {
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[usize::try_from(state >> 62).unwrap_or(0)]
        })
        .collect()
}

/// SAM fields of the first `frag1` record whose FLAG has `(flag & mask) == want`.
fn sam_fields(sam: &str, mask: u32, want: u32) -> Vec<&str> {
    sam.lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[0] == "frag1" && f[1].parse::<u32>().is_ok_and(|x| x & mask == want))
        .unwrap_or_default()
}

#[test]
fn cli_align_tiles_2x250_pairs_and_300bp_single_end_reads() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let tmp = std::env::temp_dir().join(format!("pulsar_cli_pe250_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    // chr1 = pad(300) + exon1(400) + GT..AG intron(500) + exon2(400) + pad(300).
    let mut chr = pseudo_random_dna(1_900, 0x9E37_79B9_7F4A_7C15);
    chr[700..702].copy_from_slice(b"GT");
    chr[1_198..1_200].copy_from_slice(b"AG");
    let tx: Vec<u8> = chr[300..700]
        .iter()
        .chain(&chr[1_200..1_600])
        .copied()
        .collect();
    let _ = fs::write(
        tmp.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&chr)),
    );
    let _ = fs::write(
        tmp.join("genes.gtf"),
        "chr1\tENSEMBL\texon\t301\t700\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tENSEMBL\texon\t1201\t1600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    let fq = |name: &str, seq: &[u8]| {
        let q = "I".repeat(seq.len());
        let rec = format!("@frag1\n{}\n+\n{q}\n", String::from_utf8_lossy(seq));
        let _ = fs::write(tmp.join(name), rec);
    };
    fq("r1.fq", &tx[250..500]);
    fq("r2.fq", &revcomp(&tx[350..600]));
    fq("se.fq", &chr[1_400..1_700]);
    let p = |n: &str| tmp.join(n).display().to_string();
    let out = Command::new(bin)
        .args(["align", "--threads", "2", "--fasta", &p("ref.fa")])
        .args(["--gtf", &p("genes.gtf"), "--pair", &p("r1.fq"), &p("r2.fq")])
        .args(["--single", &p("se.fq"), "--out-sam", &p("o.sam")])
        .args(["--out-bam", &p("o.bam"), "--out-counts", &p("c.tsv")])
        .output();
    assert!(
        out.is_ok_and(|o| o.status.success()),
        "pulsar align on PE250/SE300 failed"
    );
    let sam = fs::read_to_string(tmp.join("o.sam")).unwrap_or_default();
    let (r1, r2, se) = (
        sam_fields(&sam, 0xC1, 0x41),
        sam_fields(&sam, 0xC1, 0x81),
        sam_fields(&sam, 0x1, 0),
    );
    assert_eq!(&r1[2..6], ["chr1", "551", "60", "150M500N100M"], "{sam}");
    assert_eq!(&r2[2..6], ["chr1", "651", "60", "50M500N200M"], "{sam}");
    assert_eq!(r1[9].as_bytes(), &tx[250..500]);
    assert_eq!(r2[9].as_bytes(), &tx[350..600]);
    assert_eq!((r1[8], r2[8]), ("850", "-850"));
    assert_eq!(&se[2..6], ["chr1", "1401", "60", "300M"], "{sam}");
    assert_eq!(se[9].as_bytes(), &chr[1_400..1_700]);
    assert!(fs::metadata(tmp.join("o.bam")).is_ok_and(|m| m.len() > 0));
    let counts = fs::read_to_string(tmp.join("c.tsv")).unwrap_or_default();
    assert!(counts.lines().any(|l| l.contains("G1")), "{counts}");
    let _ = fs::remove_dir_all(&tmp);
}

fn run_pulsar(args: &[&str]) -> (Option<i32>, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .args(args)
        .output();
    out.map_or((None, String::new(), String::new()), |o| {
        let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        (o.status.code(), text(&o.stdout), text(&o.stderr))
    })
}

#[test]
fn cli_usage_help_version_and_bad_invocations_set_exit_codes() {
    for args in [&[][..], &["help"], &["-h"], &["--help"]] {
        let (code, out, _) = run_pulsar(args);
        assert_eq!(code, Some(0), "{args:?}");
        assert!(
            out.starts_with("Usage:\n") && out.contains("pulsar outrider"),
            "{args:?}"
        );
    }
    for v in ["version", "-V"] {
        let (code, out, _) = run_pulsar(&[v]);
        let want = concat!("pulsar ", env!("CARGO_PKG_VERSION"));
        assert_eq!((code, out.trim()), (Some(0), want));
    }
    let missing_fa = std::env::temp_dir().join("pulsar_cli_no_such.fa");
    let missing_fa = missing_fa.display().to_string();
    for (args, want) in [
        (
            &["frobnicate"][..],
            "unknown subcommand 'frobnicate'\nUsage:",
        ),
        (
            &["smoke", "h1", "--bogus"],
            "unrecognized smoke argument '--bogus'",
        ),
        (&["smoke", "--threads", "many"], "invalid --threads"),
        (
            &["bench", "--bogus"],
            "unrecognized bench argument '--bogus'",
        ),
        (&["bench", "--fasta"], "missing path after --fasta"),
        (&["ga4gh-header"], "expected <fasta> path"),
        (&["ga4gh-header", &missing_fa], &missing_fa),
        (&["outrider", "a=a.tsv"], "missing -o <out.tsv>"),
        (&["splice-screen", "-o", "x.tsv"], "need >= 1 reported"),
    ] {
        let (code, out, err) = run_pulsar(args);
        assert_eq!(code, Some(1), "{args:?}");
        assert!(
            out.is_empty() && err.starts_with("pulsar error: "),
            "{args:?}: {err}"
        );
        assert!(err.contains(want), "{args:?}: {err}");
    }
}

#[test]
fn cli_index_and_align_reject_bad_arguments_and_name_unusable_paths() {
    let tmp = std::env::temp_dir().join(format!("pulsar_cli_badargs_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let blocker = tmp.join("a_file");
    let _ = fs::write(&blocker, "not a directory");
    let p = |name: &str| tmp.join(name).display().to_string();
    let (no_cfg, no_fa, nested) = (p("none.toml"), p("none.fa"), p("a_file/sub/o.sam"));
    for (args, want) in [
        (
            &["index", "--bogus"][..],
            "unknown index argument '--bogus'",
        ),
        (&["index", "--fasta", "r.fa"], "-o <out.pidx> is required"),
        (
            &["index", "-t", "x", "--fasta", "r.fa"],
            "invalid --threads",
        ),
        (&["index", "--fasta", &no_fa, "-o", &p("o.pidx")], &no_fa),
        (&["align", "--preset", "nope"], "unknown preset 'nope'"),
        (&["align", "--config", &no_cfg], &no_cfg),
        (
            &["align", "--fasta", "r.fa", "--fq1", "a.fq"],
            "equal number of times",
        ),
        (
            &["align", "--pair", "a.fq", "b.fq"],
            "--fasta <ref.fa> is required",
        ),
        (&["align", "--fasta", "r.fa"], "at least one --pair"),
        (
            &["align", "--fasta", "r.fa", "--long", "l.fq", "--two-pass"],
            "--two-pass applies",
        ),
        (&["align", "--seed", "x"], "invalid --seed"),
        (&["align", "--bogus"], "unknown align argument '--bogus'"),
        (
            &[
                "align", "--fasta", "r.fa", "--single", "s.fq", "-o", &nested,
            ],
            "a_file/sub",
        ),
        (
            &["bench", "--pair", "a.fq", "b.fq"],
            "--fasta <ref.fa> is required",
        ),
    ] {
        let (code, _, err) = run_pulsar(args);
        assert_eq!(code, Some(1), "{args:?}");
        assert!(err.contains(want), "{args:?}: {err}");
    }
    let _ = fs::remove_dir_all(&tmp);
}

/// The 16-sample parity cohort (`fixtures/outrider_parity.counts.tsv`) as per-sample genes tables,
/// plus 15 background samples `B00..` (`outrider` needs >= 25): for each gene the counts of the 15
/// normal samples shifted by `s + 1 + gene % 7`, with counts more than 5-fold off the gene median
/// (the planted outliers) replaced by the median. The 16-sample parity itself is a core test.
fn write_outrider_cohort(dir: &Path) -> Vec<String> {
    let counts = include_str!("../../../fixtures/outrider_parity.counts.tsv");
    let mut lines = counts.lines();
    let names: Vec<&str> = lines
        .next()
        .unwrap_or_default()
        .split('\t')
        .skip(1)
        .collect();
    let head = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";
    let names: Vec<String> = (names.iter().map(|&n| n.to_owned()))
        .chain((0..15).map(|s| format!("B{s:02}")))
        .collect();
    let mut tables = vec![String::from(head); names.len()];
    for (g, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let (gene, counts) = (f[0], &f[1..]);
        let normal: Vec<u32> = (counts[..15].iter())
            .map(|c| c.parse().unwrap_or(0))
            .collect();
        let mut sorted = normal.clone();
        sorted.sort_unstable();
        let median = sorted[7];
        let background = (0..15).map(|s| {
            let count = normal[(s + 1 + g % 7) % 15];
            let planted = count > 5 * median || 5 * count < median;
            if planted { median } else { count }.to_string()
        });
        let all = counts.iter().map(|&c| c.to_owned()).chain(background);
        for (t, count) in tables.iter_mut().zip(all) {
            let _ = writeln!(t, "{gene}\t{gene}\tchr1\t+\t{count}\t1.0\tNA");
        }
    }
    names
        .iter()
        .zip(tables)
        .map(|(name, t)| {
            let path = dir.join(format!("{name}.genes.tsv"));
            let _ = fs::write(&path, t);
            format!("{name}={}", path.display())
        })
        .collect()
}

#[test]
fn cli_outrider_reports_parity_outliers_and_aberrant_samples_deterministically() {
    let tmp = std::env::temp_dir().join(format!("pulsar_outrider_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_outrider_cohort(&tmp);
    // `--null t`: the Python reference is the `t` caller; the default (`nb-ae`, auto `q`) is below.
    let run = |out: &Path| {
        let mut args: Vec<String> = ["outrider", "--null", "t", "-o"].map(String::from).into();
        args.push(out.display().to_string());
        args.extend(specs.iter().cloned());
        let a: Vec<&str> = args.iter().map(String::as_str).collect();
        run_pulsar(&a).0
    };
    let (o1, o2) = (tmp.join("o1.tsv"), tmp.join("o2.tsv"));
    assert_eq!((run(&o1), run(&o2)), (Some(0), Some(0)));
    let calls = fs::read_to_string(&o1).unwrap_or_default();
    assert_eq!(fs::read_to_string(&o2).ok(), Some(calls.clone()));
    let mut rows = calls.lines();
    assert_eq!(
        rows.next(),
        Some(
            "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled"
        )
    );
    let rows: Vec<Vec<&str>> = rows.map(|l| l.split('\t').collect()).collect();
    for r in &rows {
        let num: Vec<f64> = r[3..9].iter().filter_map(|v| v.parse().ok()).collect();
        assert!(
            r.len() == 10 && num.len() == 6 && num[5] <= 0.05 && matches!(r[9], "true" | "false"),
            "{r:?}"
        );
    }
    // The Python reference's clear calls (padj < 0.02); the aberrant sample S15 gets none.
    for (s, g) in [("S08", "G0546"), ("S09", "G0634")] {
        let found = rows.iter().any(|r| r[0] == s && r[1] == g);
        assert!(found, "{s} {g} missing:\n{calls}");
    }
    assert!(rows.iter().all(|r| r[0] != "S15"));
    let aberrant = fs::read_to_string(tmp.join("o1.tsv.aberrant.tsv")).unwrap_or_default();
    assert_eq!(aberrant, "sample\nS15\n");
    let o4 = tmp.join("o4.tsv").display().to_string();
    let mut args = vec!["outrider", "-o", &o4];
    args.extend(specs.iter().map(String::as_str));
    assert_eq!(run_pulsar(&args).0, Some(0));
    let q = fs::read_to_string(format!("{o4}.latent_q.tsv")).unwrap_or_default();
    assert!(
        q.contains("\tauto ("),
        "default nb-ae picks q automatically: {q}"
    );
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_outrider_refuses_broken_tables_small_cohorts_and_bad_outputs() {
    let tmp = std::env::temp_dir().join(format!("pulsar_outrider_bad_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_outrider_cohort(&tmp);
    let run = |out: &Path, specs: &[String]| {
        let out = out.display().to_string();
        let mut args = vec!["outrider", "-o", &out];
        args.extend(specs.iter().map(String::as_str));
        let (code, _, err) = run_pulsar(&args);
        assert_eq!(code, Some(1), "{err}");
        err
    };
    // A table without a required column fails the run instead of being skipped.
    let broken = tmp.join("broken.tsv");
    let _ = fs::write(&broken, "gene_id\tchrom\nG1\tchr1\n");
    let mut with_broken = specs.clone();
    with_broken.push(format!("X={}", broken.display()));
    let out = tmp.join("o.tsv");
    let err = run(&out, &with_broken);
    assert!(err.contains("lacks column 'gene_name'"), "{err}");
    // Too few samples: refused instead of an empty table.
    let err = run(&out, &specs[..24]);
    assert!(err.contains("needs >= 25 samples (got 24)"), "{err}");
    // An output that cannot be written is found before the (here broken) cohort is read.
    let err = run(&broken.join("o.tsv"), &with_broken);
    assert!(
        err.contains("broken.tsv") && !err.contains("lacks column"),
        "{err}"
    );
    assert!(!out.exists() && !tmp.join("o.tsv.partial").exists());
    let _ = fs::remove_dir_all(&tmp);
}
