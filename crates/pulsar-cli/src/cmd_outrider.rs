//! `pulsar outrider`: cohort expression-outlier calls (`pulsar_core::quant_outrider`) from per-sample
//! `--out-counts` gene tables.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use pulsar_core::outrider_ae::MAX_Q;
use pulsar_core::quant::GeneQuantRecord;
use pulsar_core::quant_outrider::{
    FdrMethod, OutriderConfig, OutriderNull, auto_nb_ae_latent_q,
    detect_outliers_and_aberrant_samples,
};
use pulsar_core::splicing::SpliceStrand;
use pulsar_io::partial_file::write_output;

use crate::{CliError, next_arg_path, next_parsed};

/// Parsed `pulsar outrider` arguments.
pub(crate) struct OutriderArgs {
    samples: Vec<(String, PathBuf)>,
    out: PathBuf,
    cfg: OutriderConfig,
}

pub(crate) fn parse_outrider_args(args: &[String]) -> Result<OutriderArgs, CliError> {
    let (mut samples, mut out, mut cfg) = (Vec::new(), None, OutriderConfig::default());
    let mut idx = 0;
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--max-fdr" => cfg.max_fdr = next_parsed(args, &mut idx, flag)?,
            "--min-abs-log2fc" => cfg.min_abs_log2_fc = next_parsed(args, &mut idx, flag)?,
            "--min-median-count" => cfg.min_median_count = next_parsed(args, &mut idx, flag)?,
            "--latent-q" => cfg.latent_q = Some(next_parsed(args, &mut idx, flag)?),
            "--null" => {
                cfg.null = match next_parsed::<String>(args, &mut idx, flag)?.as_str() {
                    "t" => OutriderNull::T,
                    "nb-ae" => OutriderNull::NbAe,
                    v => {
                        return Err(CliError::InvalidArgs(format!(
                            "invalid --null '{v}' (expected t | nb-ae)"
                        )));
                    }
                }
            }
            "--fdr-method" => {
                cfg.fdr_method = match next_parsed::<String>(args, &mut idx, flag)?.as_str() {
                    "bh" => FdrMethod::Bh,
                    "by" => FdrMethod::By,
                    v => {
                        return Err(CliError::InvalidArgs(format!(
                            "invalid --fdr-method '{v}' (expected bh | by)"
                        )));
                    }
                }
            }
            spec => {
                let (name, path) = spec.split_once('=').ok_or_else(|| {
                    CliError::InvalidArgs(format!("expected <sample>=<genes.tsv>, got '{spec}'"))
                })?;
                samples.push((name.to_owned(), PathBuf::from(path)));
            }
        }
        idx += 1;
    }
    let out = out.ok_or_else(|| CliError::InvalidArgs(String::from("missing -o <out.tsv>")))?;
    if cfg.null == OutriderNull::NbAe && cfg.latent_q.is_some_and(|q| q > MAX_Q) {
        let msg = format!("--latent-q must be <= {MAX_Q} with --null nb-ae");
        return Err(CliError::InvalidArgs(msg));
    }
    if samples.is_empty() {
        return Err(CliError::InvalidArgs(String::from(
            "need >= 1 <sample>=<genes.tsv>",
        )));
    }
    let mut names = BTreeSet::new();
    if let Some((dup, _)) = samples.iter().find(|(n, _)| !names.insert(n)) {
        return Err(CliError::InvalidArgs(format!(
            "duplicate sample name '{dup}'"
        )));
    }
    Ok(OutriderArgs { samples, out, cfg })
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
    cfg.latent_q = Some(c.q);
    Some(format!("{}\tauto ({how})\n", c.q))
}

pub(crate) fn execute_outrider(a: &OutriderArgs) -> Result<(), CliError> {
    let mut chroms = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len());
    for (_, path) in &a.samples {
        let at = path.display();
        let text = fs::read_to_string(path)
            .map_err(|e| std::io::Error::new(e.kind(), format!("{at}: {e}")))?;
        cohort.push(parse_genes_tsv(&text, &mut chroms).map_err(|e| match e {
            CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
            other => other,
        })?);
    }
    let mut cfg = a.cfg;
    let q_line = resolve_latent_q(&cohort, &mut cfg);
    let (calls, aberrant) = detect_outliers_and_aberrant_samples(&cohort, &[], &cfg);
    let mut out = String::from("sample\tgene_id\tlog2_fc\tz_score\tp_value\tpadj_fdr\n");
    for c in &calls {
        let name = a.samples.get(c.sample_idx).map_or("?", |s| s.0.as_str());
        let _ = writeln!(
            out,
            "{name}\t{}\t{:.6}\t{:.6}\t{:.6e}\t{:.6e}",
            c.gene_id, c.log2_fc, c.z_score, c.p_value, c.padj_fdr
        );
    }
    write_output(&a.out, out)?;
    // Aberrant samples (no gene calls; excluded from the fit): `<out>.aberrant.tsv`.
    let mut bad = String::from("sample\n");
    for s in aberrant {
        let _ = writeln!(bad, "{}", a.samples.get(s).map_or("?", |x| x.0.as_str()));
    }
    let mut path = a.out.clone().into_os_string();
    path.push(".aberrant.tsv");
    write_output(Path::new(&path), bad)?;
    // The latent dimension used (`<out>.latent_q.tsv`; `--latent-q <q>` reproduces the run).
    if let Some(line) = q_line {
        let mut path = a.out.clone().into_os_string();
        path.push(".latent_q.tsv");
        write_output(Path::new(&path), format!("latent_q\tsource\n{line}"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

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
    fn outrider_errors_name_the_failing_file() {
        let dir = std::env::temp_dir().join(format!("pulsar_outrider_err_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let bad = dir.join("bad.genes.tsv");
        let _ = fs::write(&bad, format!("{HEAD}G1\tA\tchr1\t+\tabc\t1\t1\n"));
        let missing = dir.join("missing.genes.tsv");
        let run = |p: &Path| {
            let a = OutriderArgs {
                samples: vec![(String::from("s"), p.to_path_buf())],
                out: dir.join("o.tsv"),
                cfg: OutriderConfig::default(),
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
}
