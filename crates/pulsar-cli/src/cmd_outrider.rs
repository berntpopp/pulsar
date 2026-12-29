//! `pulsar outrider`: cohort expression-outlier calls (`pulsar_core::quant_outrider`) from per-sample
//! `--out-counts` gene tables.

use std::fmt::Write as _;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use pulsar_core::index::rayon::prelude::*;
use pulsar_core::quant::GeneQuantRecord;
use pulsar_core::quant_outrider::{
    FdrMethod, OutriderConfig, OutriderNull, OutriderScreen, auto_nb_ae_latent_q,
    detect_outliers_and_aberrant_samples,
};
use pulsar_core::splicing::SpliceStrand;
use pulsar_io::error::{IoError, open_maybe_gzip};
use pulsar_io::partial_file::write_output;

#[cfg(test)]
use crate::cohort_out::MIN_COHORT;
use crate::cohort_out::{
    check_min_samples, check_output, extra_table, file_err, next_number, resolve_outrider_cfg,
    stands_apart_messages, warn_low_min_samples,
};
use crate::{CliError, next_arg_path, next_parsed};

/// Parsed `pulsar outrider` arguments.
pub(crate) struct OutriderArgs {
    pub(crate) samples: Vec<(String, PathBuf)>,
    pub(crate) out: PathBuf,
    pub(crate) cfg: OutriderConfig,
    /// `--all`: emit every tested `(sample, gene)` cell without FDR or `|log2_fc|` cuts.
    pub(crate) all: bool,
    /// Minimum cohort size (`--min-samples`, default 25).
    pub(crate) min_samples: usize,
}

fn parse_null_arg(v: &str) -> Result<OutriderNull, CliError> {
    match v {
        "t" => Ok(OutriderNull::T),
        "nb-ae" => Ok(OutriderNull::NbAe),
        _ => Err(CliError::InvalidArgs(format!(
            "invalid --null '{v}' (expected t | nb-ae)"
        ))),
    }
}

fn parse_fdr_arg(v: &str) -> Result<FdrMethod, CliError> {
    match v {
        "bh" => Ok(FdrMethod::Bh),
        "by" => Ok(FdrMethod::By),
        _ => Err(CliError::InvalidArgs(format!(
            "invalid --fdr-method '{v}' (expected bh | by)"
        ))),
    }
}

fn parse_sample_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    if spec.starts_with('-') {
        return Err(CliError::InvalidArgs(format!(
            "unknown outrider argument '{spec}'"
        )));
    }
    let (name, path) = spec.split_once('=').ok_or_else(|| {
        CliError::InvalidArgs(format!("expected <sample>=<genes.tsv>, got '{spec}'"))
    })?;
    if name.is_empty() || path.is_empty() {
        return Err(CliError::InvalidArgs(format!(
            "expected non-empty <sample>=<genes.tsv>, got '{spec}'"
        )));
    }
    Ok((name.to_owned(), PathBuf::from(path)))
}

#[derive(Default)]
struct OutriderOverrides {
    configs: Vec<PathBuf>,
    sets: Vec<String>,
    max_fdr: Option<f64>,
    min_median_count: Option<f64>,
    min_samples: Option<usize>,
}

pub(crate) fn parse_outrider_args(args: &[String]) -> Result<OutriderArgs, CliError> {
    let (mut samples, mut out, mut cfg, mut all) =
        (Vec::new(), None, OutriderConfig::default(), false);
    let (mut ov, mut idx) = (OutriderOverrides::default(), 0);
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--config" => ov.configs.push(next_arg_path(args, &mut idx, flag)?),
            "--set" => ov.sets.push(next_parsed(args, &mut idx, flag)?),
            "--max-fdr" => {
                let range = ("> 0 and <= 1", (|v| v > 0.0 && v <= 1.0) as fn(f64) -> bool);
                ov.max_fdr = Some(next_number(args, &mut idx, flag, range)?);
            }
            "--min-abs-log2fc" => {
                cfg.min_abs_log2_fc = next_number(args, &mut idx, flag, (">= 0", |v| v >= 0.0))?;
            }
            "--min-median-count" => {
                ov.min_median_count =
                    Some(next_number(args, &mut idx, flag, (">= 0", |v| v >= 0.0))?);
            }
            "--min-samples" => {
                ov.min_samples = Some(check_min_samples(next_parsed(args, &mut idx, flag)?)?);
            }
            "--latent-q" => cfg.latent_q = Some(next_parsed(args, &mut idx, flag)?),
            "--null" => cfg.null = parse_null_arg(&next_parsed::<String>(args, &mut idx, flag)?)?,
            "--fdr-method" => {
                cfg.fdr_method = parse_fdr_arg(&next_parsed::<String>(args, &mut idx, flag)?)?;
            }
            "--all" => all = true,
            spec => samples.push(parse_sample_spec(spec)?),
        }
        idx += 1;
    }
    let out = out.ok_or_else(|| CliError::InvalidArgs(String::from("missing -o <out.tsv>")))?;
    let min_samples = resolve_outrider_cfg(
        &samples,
        &ov.configs,
        &ov.sets,
        (ov.max_fdr, ov.min_median_count, ov.min_samples),
        (&out, &mut cfg),
    )?;
    Ok(OutriderArgs {
        samples,
        out,
        cfg,
        all,
        min_samples,
    })
}

fn parse_genes_tsv(text: &str, chroms: &mut Vec<String>) -> Result<Vec<GeneQuantRecord>, CliError> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let col = |name: &str| {
        head.iter()
            .position(|h| *h == name)
            .ok_or_else(|| CliError::InvalidArgs(format!("genes table lacks column '{name}'")))
    };
    let (gid, gname, chrom, strand) = (
        col("gene_id")?,
        col("gene_name")?,
        col("chrom")?,
        col("strand")?,
    );
    let (raw, tpm, fdr) = (col("raw_fragments")?, col("tpm")?, col("ase_padj_fdr")?);
    let num = |v: &str| {
        v.parse::<f64>()
            .map_err(|e| CliError::InvalidArgs(format!("'{v}': {e}")))
    };
    let mut out = Vec::new();
    for line in lines.filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| f.get(i).copied().unwrap_or_default();
        let c = chroms
            .iter()
            .position(|x| x == get(chrom))
            .unwrap_or_else(|| {
                chroms.push(get(chrom).to_owned());
                chroms.len() - 1
            });
        out.push(GeneQuantRecord {
            gene_id: get(gid).to_owned(),
            gene_name: get(gname).to_owned(),
            chrom_id: u8::try_from(c).unwrap_or(u8::MAX),
            strand: if get(strand) == "-" {
                SpliceStrand::Reverse
            } else {
                SpliceStrand::Forward
            },
            exonic_length: 0,
            raw_fragments: get(raw)
                .parse()
                .map_err(|e| CliError::InvalidArgs(format!("'{}': {e}", get(raw))))?,
            spliced_fragments: 0,
            cpm: 0.0,
            tpm: num(get(tpm))?,
            h1_alt_count: 0,
            h2_ref_count: 0,
            ase_alt_fraction: 0.5,
            ase_p_value: 1.0,
            ase_padj_fdr: num(get(fdr)).unwrap_or(1.0),
        });
    }
    Ok(out)
}

/// `--null nb-ae` without `--latent-q`: choose `q` automatically, log it, and set it in `cfg` (the
/// aberrant-sample refit reuses it). Returns the `<out>.latent_q.tsv` row.
#[expect(clippy::print_stderr, reason = "user-facing log of the chosen q")]
fn resolve_latent_q(cohort: &[Vec<GeneQuantRecord>], cfg: &mut OutriderConfig) -> Option<String> {
    if let Some(q) = cfg.latent_q {
        return Some(format!("{q}\tcli\n"));
    }
    if cfg.null != OutriderNull::NbAe {
        return None;
    }
    let c = auto_nb_ae_latent_q(cohort, cfg)?;
    let tried: Vec<String> = c
        .scores
        .iter()
        .map(|(q, a)| format!("q{q}={a:.4}"))
        .collect();
    let how = format!(
        "Gavish-Donoho rank {}; injected-outlier AUPRC {}",
        c.gd_rank,
        tried.join(" ")
    );
    eprintln!("pulsar outrider: nb-ae latent q = {} (auto: {how})", c.q);
    if let Some(warn) = c.cap_warning() {
        eprintln!("pulsar outrider: {warn}");
    }
    cfg.latent_q = Some(c.q);
    Some(format!("{}\tauto ({how})\n", c.q))
}

#[cfg(test)]
fn check_cohort_size(n: usize) -> Result<(), CliError> {
    check_cohort_size_with_min(n, MIN_COHORT)
}

fn check_cohort_size_with_min(n: usize, min_samples: usize) -> Result<(), CliError> {
    if n >= min_samples {
        warn_low_min_samples("outrider", min_samples, n);
        return Ok(());
    }
    Err(CliError::InvalidArgs(format!(
        "outrider needs >= {min_samples} samples (got {n}): in smaller cohorts even a complete loss \
         of expression is not significant, so an empty table would not mean \"no outliers\"; add \
         samples of the same tissue and protocol"
    )))
}

fn load_one_sample(path: &Path) -> Result<(Vec<GeneQuantRecord>, Vec<String>), CliError> {
    let at = path.display();
    let mut reader = open_maybe_gzip(path)?;
    let mut text = String::new();
    reader
        .read_to_string(&mut text)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
    let mut local_chroms = Vec::new();
    let recs = parse_genes_tsv(&text, &mut local_chroms).map_err(|e| match e {
        CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
        other => other,
    })?;
    Ok((recs, local_chroms))
}

fn load_cohort(a: &OutriderArgs) -> Result<Vec<Vec<GeneQuantRecord>>, CliError> {
    let parsed: Vec<Result<_, CliError>> = a
        .samples
        .par_iter()
        .map(|(_, path)| load_one_sample(path))
        .collect();
    let mut chroms: Vec<String> = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len());
    for res in parsed {
        let (mut recs, local_chroms) = res?;
        let remap: Vec<u8> = local_chroms
            .into_iter()
            .map(|name| {
                let idx = chroms.iter().position(|c| c == &name).unwrap_or_else(|| {
                    chroms.push(name);
                    chroms.len() - 1
                });
                u8::try_from(idx).unwrap_or(u8::MAX)
            })
            .collect();
        if remap.iter().enumerate().any(|(i, &g)| usize::from(g) != i) {
            for r in &mut recs {
                if let Some(&g) = remap.get(usize::from(r.chrom_id)) {
                    r.chrom_id = g;
                }
            }
        }
        cohort.push(recs);
    }
    Ok(cohort)
}

/// `<out>.aberrant.tsv`: failed samples without calls (`calls = removed`) and samples whose profile
/// no other sample shares, whose calls stay in the table (`kept`), by sample.
fn aberrant_table(names: &[(String, PathBuf)], screen: &OutriderScreen) -> String {
    let mut rows: Vec<(usize, &str)> = (screen.aberrant.iter())
        .map(|&s| {
            let empty = screen.no_reads.contains(&s);
            (
                s,
                if empty {
                    "NO_READS\tremoved"
                } else {
                    "MANY_OUTLIERS\tremoved"
                },
            )
        })
        .collect();
    let apart = screen.standing_apart.groups.iter().flatten();
    rows.extend(apart.map(|&s| (s, "STANDS_APART\tkept")));
    rows.sort_unstable();
    let mut out = String::from("sample\treason\tcalls\n");
    for (s, state) in rows {
        let _ = writeln!(
            out,
            "{}\t{state}",
            names.get(s).map_or("?", |x| x.0.as_str())
        );
    }
    out
}

/// Name every aberrant sample, and warn when too few samples are left without the removed ones.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
fn warn_aberrant(a: &OutriderArgs, screen: &OutriderScreen) {
    let name = |s: usize| a.samples.get(s).map_or("?", |x| x.0.as_str());
    for &s in &screen.aberrant {
        let why = if screen.no_reads.contains(&s) {
            "has no reads in the tested genes"
        } else {
            "has outliers in too many genes, so it probably failed; its calls are removed"
        };
        eprintln!("pulsar outrider: warning: sample '{}' {why}", name(s));
    }
    for message in stands_apart_messages(&screen.standing_apart, a.samples.len(), name) {
        eprintln!("pulsar outrider: warning: {message}");
    }
    let left = a.samples.len() - screen.aberrant.len();
    if left < a.min_samples {
        eprintln!(
            "pulsar outrider: warning: {} aberrant samples (see {}.aberrant.tsv) leave only {left} \
             of >= {} needed samples; missing calls are not evidence of normal expression",
            screen.aberrant.len(),
            a.out.display(),
            a.min_samples
        );
    }
}

fn write_table(path: &Path, text: String) -> Result<(), CliError> {
    write_output(path, text).map_err(|e| file_err(path, e))
}

pub(crate) fn execute_outrider(a: &OutriderArgs) -> Result<(), CliError> {
    check_cohort_size_with_min(a.samples.len(), a.min_samples)?;
    check_output(&a.out)?;
    let cohort = load_cohort(a)?;
    let mut cfg = a.cfg;
    if a.all {
        cfg.max_fdr = 1.0;
        cfg.min_abs_log2_fc = 0.0;
    }
    let q_line = resolve_latent_q(&cohort, &mut cfg);
    let screen = detect_outliers_and_aberrant_samples(&cohort, &cfg);
    let mut out = String::from(
        "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\n",
    );
    for c in &screen.calls {
        let name = a.samples.get(c.sample_idx).map_or("?", |s| s.0.as_str());
        let _ = writeln!(
            out,
            "{name}\t{}\t{}\t{:.4}\t{:.4}\t{:.6}\t{:.6}\t{:.6e}\t{:.6e}\t{}",
            c.gene_id,
            c.gene_name,
            c.observed_tpm,
            c.expected_tpm,
            c.log2_fc,
            c.z_score,
            c.p_value,
            c.padj_fdr,
            c.nmd_mae_coupled
        );
    }
    write_table(&a.out, out)?;
    warn_aberrant(a, &screen);
    if let Some(path) = extra_table(&a.out, ".aberrant.tsv") {
        write_table(&path, aberrant_table(&a.samples, &screen))?;
    }
    // The latent dimension used (`<out>.latent_q.tsv`; `--latent-q <q>` reproduces the run).
    if let Some(line) = q_line
        && let Some(path) = extra_table(&a.out, ".latent_q.tsv")
    {
        write_table(&path, format!("latent_q\tsource\n{line}"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::io::Write as _;

    fn args(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| (*s).to_owned()).collect()
    }

    fn err(v: &[&str]) -> String {
        parse_outrider_args(&args(v))
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default()
    }

    #[test]
    fn outrider_args_set_thresholds_and_keep_sample_order() {
        let a = parse_outrider_args(&args(&[
            "b=x/b.tsv",
            "--max-fdr",
            "0.1",
            "--min-abs-log2fc",
            "1.5",
            "--min-median-count",
            "3",
            "--latent-q",
            "4",
            "-o",
            "out.tsv",
            "a=a.tsv",
        ]));
        let Ok(a) = a else {
            panic!("valid args rejected");
        };
        let names: Vec<&str> = a.samples.iter().map(|s| s.0.as_str()).collect();
        assert_eq!(names, ["b", "a"]);
        assert_eq!(a.samples[0].1, PathBuf::from("x/b.tsv"));
        assert_eq!(a.out, PathBuf::from("out.tsv"));
        let c = &a.cfg;
        let got = [c.max_fdr, c.min_abs_log2_fc, c.min_median_count];
        let want = [0.1, 1.5, 3.0];
        assert!(
            got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-12),
            "{got:?}"
        );
        assert_eq!(c.latent_q, Some(4));
        assert_eq!(c.null, OutriderNull::NbAe, "nb-ae is the default");
        assert!(err(&["--null", "nb-ml", "-o", "o", "a=a.tsv"]).contains("invalid --null"));
        assert_eq!(c.fdr_method, FdrMethod::Bh);
        let t = parse_outrider_args(&args(&[
            "--null",
            "t",
            "--fdr-method",
            "by",
            "-o",
            "o",
            "a=a.tsv",
        ]));
        assert_eq!(
            t.ok().map(|a| (a.cfg.null, a.cfg.fdr_method)),
            Some((OutriderNull::T, FdrMethod::By))
        );
    }

    #[test]
    fn outrider_args_reject_missing_output_values_and_bad_numbers() {
        assert!(err(&["a=a.tsv"]).contains("missing -o"));
        assert!(err(&["a=a.tsv", "-o"]).contains("missing path after -o"));
        assert!(err(&["-o", "o.tsv", "--max-fdr", "x"]).contains("invalid --max-fdr"));
        assert!(err(&["-o", "o.tsv", "--latent-q", "-1"]).contains("invalid --latent-q"));
        assert!(err(&["-o", "o.tsv", "--min-median-count"]).contains("missing path after"));
        assert!(err(&["-o", "o.tsv", "--null", "nb"]).contains("invalid --null 'nb'"));
        let q32 = ["--latent-q", "32", "-o", "o", "a=a.tsv", "--null", "t"];
        assert!(err(&q32[..5]).contains("--latent-q must be <= 31 with --null nb-ae"));
        assert!(
            parse_outrider_args(&args(&q32)).is_ok(),
            "the t null ignores q"
        );
        assert!(err(&["-o", "o.tsv", "--fdr-method", "x"]).contains("invalid --fdr-method 'x'"));
        let bad_spec = err(&["-o", "o.tsv", "a.tsv"]);
        assert!(bad_spec.contains("expected <sample>=<genes.tsv>, got 'a.tsv'"));
        assert!(
            err(&["-o", "o.tsv", "--bogus=1", "a=a.tsv"]).contains("unknown outrider argument")
        );
        assert!(err(&["-o", "o.tsv", "=a.tsv"]).contains("non-empty"));
        assert!(err(&["-o", "o.tsv", "a="]).contains("non-empty"));
    }

    const HEAD: &str = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";

    #[test]
    fn genes_table_maps_columns_by_name_and_shares_chromosome_ids() {
        // Columns in another order than `--out-counts` writes them: lookup is by header name.
        let one = "tpm\tgene_id\tase_padj_fdr\tstrand\traw_fragments\tchrom\tgene_name\n\
                   2.5\tG1\tNA\t-\t40\tchr2\tA1\n\n";
        let two = format!("{HEAD}G2\tB2\tchr7\t+\t9\t1\t0.01\nG3\tB3\tchr2\t+\t5\t1\t0.5\n");
        let mut chroms = Vec::new();
        let a = parse_genes_tsv(one, &mut chroms).unwrap_or_default();
        let b = parse_genes_tsv(&two, &mut chroms).unwrap_or_default();
        assert_eq!(chroms, ["chr2", "chr7"]);
        assert_eq!((a.len(), b.len()), (1, 2), "blank lines are skipped");
        let g1 = &a[0];
        assert_eq!((g1.gene_id.as_str(), g1.gene_name.as_str()), ("G1", "A1"));
        assert_eq!(
            (g1.chrom_id, g1.strand, g1.raw_fragments),
            (0, SpliceStrand::Reverse, 40)
        );
        assert!((g1.tpm - 2.5).abs() < 1e-12);
        assert!(
            (g1.ase_padj_fdr - 1.0).abs() < 1e-12,
            "NA ASE FDR reads as 1"
        );
        assert_eq!(
            (b[0].chrom_id, b[1].chrom_id, b[0].strand),
            (1, 0, SpliceStrand::Forward)
        );
        assert!((b[0].ase_padj_fdr - 0.01).abs() < 1e-12);
    }

    #[test]
    fn genes_table_rejects_missing_columns_and_non_numeric_tpm() {
        let msg = |t: &str| {
            parse_genes_tsv(t, &mut Vec::new())
                .err()
                .map(|e| e.to_string())
                .unwrap_or_default()
        };
        assert!(msg(&HEAD.replace("\ttpm", "\tTPM")).contains("lacks column 'tpm'"));
        assert!(msg("").contains("lacks column 'gene_id'"));
        assert!(msg(&format!("{HEAD}G1\tA\tchr1\t+\t4\tlots\t1\n")).contains("'lots'"));
        // A corrupt count must not read as a 0-count dropout.
        assert!(msg(&format!("{HEAD}G1\tA\tchr1\t+\tabc\t1\t1\n")).contains("'abc'"));
    }

    #[test]
    fn outrider_args_reject_empty_cohort_and_duplicate_names() {
        assert!(err(&["-o", "o.tsv"]).contains("need >= 1"));
        let dup = err(&["-o", "o.tsv", "a=x.tsv", "b=y.tsv", "a=z.tsv"]);
        assert!(dup.contains("duplicate sample name 'a'"), "{dup}");
    }

    #[test]
    fn outrider_args_reject_thresholds_that_would_drop_every_call() {
        for (flag, bad) in [
            ("--max-fdr", ["NaN", "-1", "0", "1.5"]),
            ("--min-abs-log2fc", ["NaN", "-0.5", "inf", "-inf"]),
            ("--min-median-count", ["NaN", "-1", "inf", "-inf"]),
        ] {
            for v in bad {
                let msg = err(&["-o", "o.tsv", flag, v, "a=a.tsv"]);
                assert!(
                    msg.contains(&format!("{flag} must be")),
                    "{flag} {v}: {msg}"
                );
            }
        }
        for ok in [["--max-fdr", "1"], ["--min-abs-log2fc", "0"]] {
            assert_eq!(err(&["-o", "o.tsv", ok[0], ok[1], "a=a.tsv"]), "");
        }
    }

    #[test]
    fn outrider_refuses_cohorts_without_power() {
        for n in [1, 3, 24] {
            let msg = check_cohort_size(n).err().map(|e| e.to_string());
            assert!(
                msg.is_some_and(|m| m.contains("needs >= 25 samples")),
                "{n}"
            );
        }
        assert!(check_cohort_size(25).is_ok());
    }

    #[test]
    fn outrider_errors_name_the_failing_file() {
        let dir = std::env::temp_dir().join(format!("pulsar_outrider_err_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let bad = dir.join("bad.genes.tsv");
        let _ = fs::write(&bad, format!("{HEAD}G1\tA\tchr1\t+\tabc\t1\t1\n"));
        let missing = dir.join("missing.genes.tsv");
        let run = |p: &Path| {
            let a = OutriderArgs {
                samples: (0..MIN_COHORT)
                    .map(|i| (format!("s{i}"), p.to_path_buf()))
                    .collect(),
                out: dir.join("o.tsv"),
                cfg: OutriderConfig::default(),
                all: false,
                min_samples: MIN_COHORT,
            };
            execute_outrider(&a)
                .err()
                .map(|e| e.to_string())
                .unwrap_or_default()
        };
        let (m1, m2) = (run(&missing), run(&bad));
        let _ = fs::remove_dir_all(&dir);
        assert!(m1.contains("missing.genes.tsv"), "{m1}");
        assert!(m2.contains("bad.genes.tsv") && m2.contains("'abc'"), "{m2}");
    }

    #[test]
    fn latent_q_row_records_cli_q_and_skips_the_t_default() {
        let mut cfg = OutriderConfig {
            latent_q: Some(7),
            null: OutriderNull::NbAe,
            ..OutriderConfig::default()
        };
        assert_eq!(resolve_latent_q(&[], &mut cfg).as_deref(), Some("7\tcli\n"));
        let mut t = OutriderConfig {
            null: OutriderNull::T,
            ..OutriderConfig::default()
        };
        assert_eq!(resolve_latent_q(&[], &mut t), None);
        // nb-ae without --latent-q and no testable cohort: nothing chosen, q stays unset.
        cfg.latent_q = None;
        assert_eq!(resolve_latent_q(&[], &mut cfg), None);
        assert_eq!(cfg.latent_q, None);
    }

    #[test]
    fn outrider_reads_tsv_gz_and_all_emits_full_columns() {
        let dir = std::env::temp_dir().join(format!("pulsar_outrider_gz_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let mut samples = Vec::new();
        for s in 0..25usize {
            let mut body = String::from(HEAD);
            for g in 0..4usize {
                let (cnt, tpm, fdr) = if s == 0 && g == 0 {
                    (5, 0.5, "0.001")
                } else {
                    (100 + ((s * 7 + g * 13) % 17), 10.0, "NA")
                };
                let _ = writeln!(body, "G{g}\tSYM{g}\tchr1\t+\t{cnt}\t{tpm}\t{fdr}");
            }
            let p = dir.join(format!("S{s}.genes.tsv.gz"));
            let mut enc = flate2::write::GzEncoder::new(
                fs::File::create(&p).expect("create gz"),
                flate2::Compression::fast(),
            );
            enc.write_all(body.as_bytes()).expect("write gz");
            enc.finish().expect("finish gz");
            samples.push(format!("S{s}={}", p.display()));
        }
        let out = dir.join("all.tsv");
        let mut argv = vec![
            String::from("--null"),
            String::from("t"),
            String::from("--all"),
            String::from("-o"),
            out.display().to_string(),
        ];
        argv.extend(samples);
        let parsed = parse_outrider_args(&argv).expect("parse --all");
        assert!(parsed.all);
        execute_outrider(&parsed).expect("execute outrider on .tsv.gz");
        let txt = fs::read_to_string(&out).expect("read out");
        let mut lines = txt.lines();
        assert_eq!(
            lines.next(),
            Some(
                "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled"
            )
        );
        let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
        assert_eq!(rows.len(), 25 * 4, "all 100 (sample, gene) cells emitted");
        let s0g0 = rows
            .iter()
            .find(|r| r[0] == "S0" && r[1] == "G0")
            .expect("S0 G0 present");
        assert_eq!(s0g0[2], "SYM0");
        assert_eq!(s0g0[3], "0.5000");
        assert_eq!(s0g0[9], "true");
        let _ = fs::remove_dir_all(&dir);
    }
}
