//! Contract with `pulsar-sim` (v0.2.9, commit `94941bc0f24515de394db8d59632500367100698`): pulsar's
//! native tables match the columns `pulsar-sim` reads (`--out-fraser`, `--out-counts`,
//! `--out-fusions`, `splice-screen`, `outrider`), and `pulsar-sim v0.2.9` scores them directly
//! alongside its stratified `ScoreReport` schema.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

/// Pinned `pulsar-sim` release (tag `v0.2.9`, commit `94941bc0f24515de394db8d59632500367100698`).
const SIM_VERSION: &str = "0.2.9";

/// Columns of `align --out-fraser` read by `score-junction-counts` and `score-outliers`.
const FRASER: [&str; 7] = [
    "sample_id",
    "chrom",
    "donor_0b",
    "acceptor_0b",
    "n_split",
    "u_nonsplit",
    "p_value",
];
/// Native columns of `pulsar splice-screen` read by `score-outliers --format pulsar-fraser`.
const SPLICE_SCREEN: [&str; 5] = ["sample", "chrom", "donor_0b", "acceptor_0b", "p_value"];
/// Native columns of `pulsar outrider` read by `score-outliers --format outrider`.
const OUTRIDER: [&str; 3] = ["sample", "gene_id", "p_value"];
/// Columns of `align --out-counts` read by `score-counts`.
const COUNTS: [&str; 2] = ["gene_id", "raw_fragments"];
/// Native 0-based columns of `align --out-fusions` read by `score-fusions` (`bp_{a,b}_0b + 1`).
const FUSIONS: [&str; 4] = ["chrom_a", "bp_a_0b", "chrom_b", "bp_b_0b"];

/// Top-level `ScoreReport` keys (17 legacy metrics + `v0.2.8` `stratified` block).
const SCORE_REPORT_KEYS: [&str; 18] = [
    "mapping_precision",
    "mapping_recall",
    "mapping_f1",
    "base_cigar_accuracy",
    "edit_diff",
    "junction_f1_0bp",
    "junction_f1_10bp",
    "read_junction_recall_0bp",
    "read_junction_precision_0bp",
    "snp_f1",
    "indel_f1",
    "cigar_indel_recall",
    "editing_fpr",
    "mec_switch_error",
    "phase_block_n50",
    "ase_spearman_r",
    "asj_f1",
    "stratified",
];
const STRATIFIED_BUCKETS: [&str; 3] = ["dp8", "near_sj", "homopolymer_flank"];
const STRATUM_KEYS: [&str; 10] = [
    "n_truth_snp",
    "n_cand_snp",
    "snp_precision",
    "snp_recall",
    "snp_f1",
    "n_truth_indel",
    "n_cand_indel",
    "indel_precision",
    "indel_recall",
    "indel_f1",
];

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn sim_dir() -> PathBuf {
    std::env::var_os("PULSAR_SIM_DIR")
        .map_or_else(|| repo_root().join("../pulsar-sim"), PathBuf::from)
}

fn sim_bin() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("PULSAR_SIM_BIN") {
        return Some(PathBuf::from(p));
    }
    let dir = sim_dir();
    ["target/release/pulsar-sim", "target/debug/pulsar-sim"]
        .into_iter()
        .map(|rel| dir.join(rel))
        .find(|p| p.is_file())
}

fn require_sim() -> bool {
    std::env::var("PULSAR_REQUIRE_SIM").as_deref() == Ok("1")
}

fn assert_tsv_header(path: &Path, wanted: &[&str], require_rows: bool) -> io::Result<()> {
    let text = fs::read_to_string(path)?;
    let header: Vec<&str> = text.lines().next().unwrap_or("").split('\t').collect();
    for col in wanted {
        assert!(header.contains(col), "{} lost column {col}", path.display());
    }
    if require_rows {
        assert!(text.lines().count() > 1, "{} is empty", path.display());
    }
    Ok(())
}

fn run_pulsar(args: &[String]) -> io::Result<()> {
    let out = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .args(args)
        .output()?;
    assert!(
        out.status.success(),
        "pulsar {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(())
}

fn run_sim_json(bin: &Path, args: &[&str]) -> io::Result<Value> {
    let out = Command::new(bin).args(args).output()?;
    assert!(
        out.status.success(),
        "pulsar-sim {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// `n` copies of the table `path`, each under its own name.
fn cohort_specs(path: &Path, n: usize) -> io::Result<Vec<String>> {
    (0..n)
        .map(|i| {
            let copy = path.with_extension(format!("{i}.tsv"));
            fs::copy(path, &copy)?;
            Ok(format!("S{i:02}={}", copy.display()))
        })
        .collect()
}

#[test]
fn pulsar_tables_have_the_columns_pulsar_sim_v029_reads() -> io::Result<()> {
    let golden = repo_root().join("fixtures/golden");
    let tmp = std::env::temp_dir().join(format!("pulsar_sim_contract_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp)?;
    let (fraser, counts, fusions) = (
        tmp.join("fraser.tsv"),
        tmp.join("counts.tsv"),
        tmp.join("fusions.tsv"),
    );
    let s = |p: PathBuf| p.display().to_string();
    run_pulsar(&[
        "align".into(),
        "--preset".into(),
        "sr".into(),
        "--threads".into(),
        "2".into(),
        "--fasta".into(),
        s(golden.join("reference.fa")),
        "--gtf".into(),
        s(golden.join("transcripts.gtf")),
        "--pair".into(),
        s(golden.join("sr/R1.fq.gz")),
        s(golden.join("sr/R2.fq.gz")),
        "-o".into(),
        s(tmp.join("out.sam")),
        "--out-fraser".into(),
        s(fraser.clone()),
        "--out-counts".into(),
        s(counts.clone()),
        "--out-fusions".into(),
        s(fusions.clone()),
    ])?;
    assert_tsv_header(&fraser, &FRASER, true)?;
    assert_tsv_header(&counts, &COUNTS, true)?;
    assert_tsv_header(&fusions, &FUSIONS, false)?;

    let (screen, outrider) = (tmp.join("screen.tsv"), tmp.join("outrider.tsv"));
    let mut ss = vec![
        "splice-screen".into(),
        "--null".into(),
        "loo-bb".into(),
        "-o".into(),
        s(screen.clone()),
    ];
    ss.extend(cohort_specs(&fraser, 25)?);
    run_pulsar(&ss)?;
    assert_tsv_header(&screen, &SPLICE_SCREEN, false)?;

    let mut ou = vec![
        "outrider".into(),
        "--null".into(),
        "t".into(),
        "-o".into(),
        s(outrider.clone()),
    ];
    ou.extend(cohort_specs(&counts, 25)?);
    run_pulsar(&ou)?;
    assert_tsv_header(&outrider, &OUTRIDER, false)?;
    let _ = fs::remove_dir_all(&tmp);
    Ok(())
}

/// With a `pulsar-sim` checkout at hand, verify it is `v0.2.9` and references every pinned column
/// and stratified bucket key. Set `PULSAR_REQUIRE_SIM=1` to fail when no checkout is present.
#[test]
fn pulsar_sim_v029_checkout_still_reads_the_pinned_columns() -> io::Result<()> {
    let sim = sim_dir();
    let score_src = sim.join("crates/sim-score/src");
    if !score_src.exists() {
        assert!(
            !require_sim(),
            "PULSAR_REQUIRE_SIM=1 set, but {} is missing",
            sim.display()
        );
        return Ok(());
    }
    let manifest = fs::read_to_string(sim.join("Cargo.toml"))?;
    assert!(
        manifest.contains(&format!("version = \"{SIM_VERSION}\"")),
        "expected pulsar-sim {SIM_VERSION} in {}",
        sim.display()
    );
    let mut src = String::new();
    for entry in fs::read_dir(&score_src)? {
        let p = entry?.path();
        if p.extension().is_some_and(|e| e == "rs") {
            src += &fs::read_to_string(&p)?;
        }
    }
    for col in FRASER
        .iter()
        .chain(&SPLICE_SCREEN)
        .chain(&OUTRIDER)
        .chain(&COUNTS)
        .chain(&FUSIONS)
    {
        assert!(
            src.contains(&format!("\"{col}\"")),
            "pulsar-sim sim-score no longer reads \"{col}\": update this contract"
        );
    }
    for bucket in STRATIFIED_BUCKETS {
        assert!(
            src.contains(&format!("pub {bucket}:")),
            "pulsar-sim sim-score no longer exposes stratified.{bucket}: update this contract"
        );
    }
    Ok(())
}

fn check_score_fusions_tolerance_zero(bin: &Path, tmp: &Path) -> io::Result<()> {
    let truth = tmp.join("truth_fusions.tsv");
    fs::write(
        &truth,
        "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tclass\tsplit_reads\tspanning_pairs\n\
         chr1\t1239\t1240\tchr2\t5839\t5840\tF1\t.\t+\t-\ttranslocation\t12\t3\n",
    )?;
    let exact = tmp.join("pulsar_fusions_exact.tsv");
    fs::write(
        &exact,
        "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\n\
         chr1\t1239\t+\tchr2\t5839\t-\t12\tr1\tG1\tG2\n",
    )?;
    let (t_str, e_str) = (truth.display().to_string(), exact.display().to_string());
    let hit = run_sim_json(
        bin,
        &[
            "score-fusions",
            "--truth",
            &t_str,
            "--calls",
            &e_str,
            "--tolerance",
            "0",
        ],
    )?;
    assert_eq!(
        (hit["tolerance"].as_u64(), hit["tp_calls"].as_u64()),
        (Some(0), Some(1))
    );
    assert!(
        (hit["f1"].as_f64().unwrap_or(0.0) - 1.0).abs() < 1e-12,
        "{hit}"
    );

    // 1-based coords in 0-based `bp_{a,b}_0b` must miss at `--tolerance 0` (guards the `+1` offset).
    let off = tmp.join("pulsar_fusions_off1.tsv");
    fs::write(
        &off,
        "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\n\
         chr1\t1240\t+\tchr2\t5840\t-\t12\tr1\tG1\tG2\n",
    )?;
    let o_str = off.display().to_string();
    let miss = run_sim_json(
        bin,
        &[
            "score-fusions",
            "--truth",
            &t_str,
            "--calls",
            &o_str,
            "--tolerance",
            "0",
        ],
    )?;
    assert_eq!(miss["tp_calls"].as_u64(), Some(0), "{miss}");
    Ok(())
}

fn check_score_outliers_case(
    bin: &Path,
    tmp: &Path,
    format: &str,
    truth_body: &str,
    calls_body: &str,
) -> io::Result<()> {
    let truth = tmp.join(format!("truth_{format}.tsv"));
    let calls = tmp.join(format!("calls_{format}.tsv"));
    fs::write(&truth, truth_body)?;
    fs::write(&calls, calls_body)?;
    let (t_str, c_str) = (truth.display().to_string(), calls.display().to_string());
    let score = run_sim_json(
        bin,
        &[
            "score-outliers",
            "--truth",
            &t_str,
            "--calls",
            &c_str,
            "--format",
            format,
        ],
    )?;
    assert_eq!(
        (
            score["n_truth"].as_u64(),
            score["tp"].as_u64(),
            score["fp"].as_u64()
        ),
        (Some(1), Some(1), Some(0)),
        "{format}: {score}"
    );
    assert!(
        (score["auprc"].as_f64().unwrap_or(0.0) - 1.0).abs() < 1e-12,
        "{format}: {score}"
    );
    Ok(())
}

fn check_stratified_score_report(bin: &Path, tmp: &Path) -> io::Result<()> {
    let sim_out = tmp.join("sim_sr");
    let sim_str = sim_out.display().to_string();
    let _ = run_sim_json(
        bin,
        &[
            "simulate",
            "--mode",
            "sr",
            "--reads",
            "40",
            "--seed",
            "42",
            "--out-dir",
            &sim_str,
        ],
    )?;
    let vcf = sim_out.join("truth_variants.vcf").display().to_string();
    let with_vcf = run_sim_json(bin, &["score", "--truth-dir", &sim_str, "--vcf", &vcf])?;
    let Some(obj) = with_vcf.as_object() else {
        assert!(with_vcf.is_object(), "expected JSON object: {with_vcf}");
        return Ok(());
    };
    for key in SCORE_REPORT_KEYS {
        assert!(obj.contains_key(key), "ScoreReport missing key '{key}'");
    }
    let Some(strata) = obj["stratified"].as_object() else {
        assert!(obj["stratified"].is_object(), "stratified not an object");
        return Ok(());
    };
    for bucket in STRATIFIED_BUCKETS {
        let b = strata.get(bucket).and_then(Value::as_object);
        assert!(
            b.is_some(),
            "stratified.{bucket} missing or null: {strata:?}"
        );
        if let Some(map) = b {
            for key in STRATUM_KEYS {
                assert!(map.contains_key(key), "stratified.{bucket} missing '{key}'");
            }
        }
    }
    let no_vcf = run_sim_json(bin, &["score", "--truth-dir", &sim_str])?;
    assert!(no_vcf["stratified"]["dp8"]["snp_f1"].is_null());
    Ok(())
}

/// End-to-end contract against a built `pulsar-sim v0.2.9` binary (`PULSAR_SIM_BIN` or
/// `<PULSAR_SIM_DIR>/target/{release,debug}/pulsar-sim`). Fails if `PULSAR_REQUIRE_SIM=1` and absent.
#[test]
fn pulsar_sim_v029_binary_scores_native_pulsar_tables_and_stratified_report() -> io::Result<()> {
    let Some(bin) = sim_bin() else {
        assert!(
            !require_sim(),
            "PULSAR_REQUIRE_SIM=1 set, but no pulsar-sim binary found (set PULSAR_SIM_BIN)"
        );
        return Ok(());
    };
    let ver = Command::new(&bin).arg("--version").output()?;
    assert!(ver.status.success(), "{ver:?}");
    let ver_str = String::from_utf8_lossy(&ver.stdout);
    assert!(
        ver_str
            .trim()
            .starts_with(&format!("pulsar-sim {SIM_VERSION}")),
        "expected pulsar-sim {SIM_VERSION}, got '{ver_str}'"
    );

    let tmp = std::env::temp_dir().join(format!("pulsar_sim_v029_bin_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp)?;
    check_score_fusions_tolerance_zero(&bin, &tmp)?;
    check_score_outliers_case(
        &bin,
        &tmp,
        "pulsar-fraser",
        "sample_id\tgene_id\tjunction_id\tchrom\tintron_start_0b\tintron_end_0b\n\
         CASE_01\tG1\tJ1\tchr1\t100\t200\n",
        "sample\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\ttotal_denom\tjaccard\tdelta_jaccard\tp_value\tpadj_fdr\tn_split_ambiguous\n\
         CASE_01\tchr1\t100\t200\t+\t5\t100\t0.05\t-0.80\t1e-8\t1e-6\t0\n\
         CTRL_01\tchr1\t100\t200\t+\t90\t100\t0.90\t0.00\t0.90\t1.00\t0\n",
    )?;
    check_score_outliers_case(
        &bin,
        &tmp,
        "outrider",
        "sample_id\tgene_id\tz\nCASE_01\tG1\t-4.0\n",
        "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\n\
         CASE_01\tG1\tSYM1\t1.0\t20.0\t-4.3\t-4.0\t1e-7\t1e-5\tfalse\n\
         CTRL_01\tG1\tSYM1\t20.0\t20.0\t0.0\t0.0\t0.8\t1.0\tfalse\n",
    )?;
    check_stratified_score_report(&bin, &tmp)?;
    let _ = fs::remove_dir_all(&tmp);
    Ok(())
}
