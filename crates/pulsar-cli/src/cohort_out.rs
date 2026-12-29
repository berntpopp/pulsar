//! Checks shared by the cohort commands (`splice-screen`, `outrider`).

use std::collections::BTreeSet;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use pulsar_core::cohort_guard::StandingApart;
use pulsar_core::config::{OutlierParams, PulsarConfig};
use pulsar_core::splicing::Fraser2OutlierConfig;
use pulsar_io::error::IoError;
use pulsar_io::partial_file::{PartialFile, is_device_path};

use crate::{CliError, next_parsed};

/// Smallest cohort (reported + panel) that gets any output; below it no null is calibrated and a
/// lost gene or junction cannot reach significance.
pub(crate) const MIN_COHORT: usize = 25;

/// The next value of `flag`, a finite number accepted by `ok` (NaN would silently drop every call).
pub(crate) fn next_number(
    args: &[String],
    idx: &mut usize,
    flag: &str,
    (range, ok): (&str, fn(f64) -> bool),
) -> Result<f64, CliError> {
    let v: f64 = next_parsed(args, idx, flag)?;
    if v.is_finite() && ok(v) {
        return Ok(v);
    }
    Err(CliError::InvalidArgs(format!(
        "{flag} must be {range} (got {v})"
    )))
}

/// Validate that `min_samples >= 1`.
pub(crate) fn check_min_samples(min_samples: usize) -> Result<usize, CliError> {
    if min_samples == 0 {
        return Err(CliError::InvalidArgs(
            "--min-samples must be >= 1".to_owned(),
        ));
    }
    Ok(min_samples)
}

/// Warn on stderr when a cohort command is allowed to run below the calibrated 25-sample floor.
#[expect(clippy::print_stderr, reason = "user-facing low-cohort warning")]
pub(crate) fn warn_low_min_samples(cmd: &str, min_samples: usize, n_samples: usize) {
    if min_samples < MIN_COHORT {
        eprintln!(
            "pulsar {cmd}: warning: --min-samples {min_samples} is below the calibrated cohort \
             floor ({MIN_COHORT}); with {n_samples} samples outlier statistics may be underpowered"
        );
    }
}

fn toml_sets_key(text: &str, target_section: &str, target_key: &str) -> bool {
    let mut section = "";
    for raw in text.lines() {
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.starts_with('[') && line.ends_with(']') {
            section = line[1..line.len() - 1].trim();
        } else if section == target_section
            && line
                .split_once('=')
                .is_some_and(|(k, _)| k.trim() == target_key)
        {
            return true;
        }
    }
    false
}

/// Tracks `[splice_screen]` keys explicitly set by `--config` or `--set`, so resetting a key back
/// to its default overrides `[outlier]` from an earlier config file.
#[derive(Default, Clone, Copy)]
pub(crate) struct SpliceScreenExplicit {
    max_fdr: bool,
    min_coverage: bool,
    min_delta_jaccard: bool,
}

/// Load layered `PulsarConfig` for cohort commands (`Default` → `--config` → repeatable `--set`).
/// When `splice_screen_defaults` is true, `splice_screen.max_fdr` starts at
/// `Fraser2OutlierConfig::default().max_fdr` (`0.10`) unless explicitly set.
pub(crate) fn load_cohort_config(
    configs: &[PathBuf],
    sets: &[String],
    splice_screen_defaults: bool,
) -> Result<(PulsarConfig, SpliceScreenExplicit), CliError> {
    let (mut cfg, mut exp) = (PulsarConfig::default(), SpliceScreenExplicit::default());
    if splice_screen_defaults {
        cfg.splice_screen.max_fdr = Fraser2OutlierConfig::default().max_fdr;
    }
    for path in configs {
        let text = fs::read_to_string(path).map_err(|e| file_err(path, e))?;
        let prev_fdr = cfg.splice_screen.max_fdr;
        cfg.apply_toml_str(&text).map_err(CliError::InvalidArgs)?;
        if toml_sets_key(&text, "splice_screen", "max_fdr") {
            exp.max_fdr = true;
        } else if splice_screen_defaults {
            cfg.splice_screen.max_fdr = prev_fdr;
        }
        exp.min_coverage |= toml_sets_key(&text, "splice_screen", "min_coverage");
        exp.min_delta_jaccard |= toml_sets_key(&text, "splice_screen", "min_delta_jaccard");
    }
    for kv in sets {
        let prev_fdr = cfg.splice_screen.max_fdr;
        cfg.apply_set_override(kv)
            .map_err(|e| CliError::InvalidArgs(format!("invalid --set '{kv}': {e}")))?;
        match kv.split_once('=').map_or("", |(k, _)| k.trim()) {
            "preset" if splice_screen_defaults => cfg.splice_screen.max_fdr = prev_fdr,
            "splice_screen.max_fdr" => exp.max_fdr = true,
            "splice_screen.min_coverage" => exp.min_coverage = true,
            "splice_screen.min_delta_jaccard" => exp.min_delta_jaccard = true,
            _ => {}
        }
    }
    Ok((cfg, exp))
}

/// Resolve `Fraser2OutlierConfig` for `splice-screen` from `[outlier]` and `[splice_screen]`,
/// keeping `Fraser2OutlierConfig::default()` bit-identical when neither section overrides a field.
pub(crate) fn splice_screen_outlier_cfg(
    pcfg: &PulsarConfig,
    exp: SpliceScreenExplicit,
) -> Fraser2OutlierConfig {
    let def_o = OutlierParams::default();
    let mut out = Fraser2OutlierConfig {
        pseudocount: pcfg.outlier.pseudocount,
        rho_dispersion: pcfg.outlier.rho_dispersion,
        min_coverage: if exp.min_coverage {
            pcfg.splice_screen.min_coverage
        } else {
            pcfg.outlier.min_coverage
        },
        min_delta_jaccard: if exp.min_delta_jaccard {
            pcfg.splice_screen.min_delta_jaccard
        } else {
            pcfg.outlier.min_delta_jaccard
        },
        max_fdr: pcfg.splice_screen.max_fdr,
    };
    if !exp.max_fdr && pcfg.outlier.fdr_alpha.to_bits() != def_o.fdr_alpha.to_bits() {
        out.max_fdr = pcfg.outlier.fdr_alpha;
    }
    out
}

/// Reject duplicate sample names across reported (and optional panel) cohorts.
pub(crate) fn check_unique_names<'a>(
    samples: impl IntoIterator<Item = &'a (String, PathBuf)>,
) -> Result<(), CliError> {
    let mut names = BTreeSet::new();
    if let Some((dup, _)) = samples.into_iter().find(|(n, _)| !names.insert(n.as_str())) {
        return Err(CliError::InvalidArgs(format!(
            "duplicate sample name '{dup}'"
        )));
    }
    Ok(())
}

/// Resolve `outrider` thresholds from layered `--config` / `--set` and explicit CLI overrides,
/// and validate sample uniqueness and output/config path collisions.
pub(crate) fn resolve_outrider_cfg(
    samples: &[(String, PathBuf)],
    configs: &[PathBuf],
    sets: &[String],
    (cli_max_fdr, cli_min_median, cli_min_samples): (Option<f64>, Option<f64>, Option<usize>),
    (out, cfg): (&Path, &mut pulsar_core::quant_outrider::OutriderConfig),
) -> Result<usize, CliError> {
    use pulsar_core::outrider_ae::MAX_Q;
    use pulsar_core::quant_outrider::OutriderNull;
    let (pcfg, _) = load_cohort_config(configs, sets, false)?;
    cfg.max_fdr = cli_max_fdr.unwrap_or(pcfg.outlier.fdr_alpha);
    if !(cfg.max_fdr.is_finite() && cfg.max_fdr > 0.0 && cfg.max_fdr <= 1.0) {
        return Err(CliError::InvalidArgs(format!(
            "outlier.fdr_alpha must be > 0 and <= 1 (got {})",
            cfg.max_fdr
        )));
    }
    cfg.min_median_count = cli_min_median.unwrap_or_else(|| f64::from(pcfg.outlier.min_coverage));
    let min_samples = check_min_samples(cli_min_samples.unwrap_or(pcfg.splice_screen.min_samples))?;
    if cfg.null == OutriderNull::NbAe && cfg.latent_q.is_some_and(|q| q > MAX_Q) {
        return Err(CliError::InvalidArgs(format!(
            "--latent-q must be <= {MAX_Q} with --null nb-ae"
        )));
    }
    if samples.is_empty() {
        return Err(CliError::InvalidArgs(String::from(
            "need >= 1 <sample>=<genes.tsv>",
        )));
    }
    check_unique_names(samples)?;
    let cfg_ins: Vec<_> = configs
        .iter()
        .map(|p| (String::from("--config"), p.clone()))
        .collect();
    crate::align_args::check_cohort_paths(
        samples.iter().chain(&cfg_ins),
        out,
        &[".aberrant.tsv", ".latent_q.tsv"],
    )?;
    Ok(min_samples)
}

/// A filesystem error naming `path`.
pub(crate) fn file_err(path: &Path, source: io::Error) -> CliError {
    CliError::PulsarIo(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

/// Warnings on the samples that stand apart: one per group, or a single one on the design if they are
/// too many of the `total` samples to be exceptions.
pub(crate) fn stands_apart_messages<'a>(
    apart: &StandingApart,
    total: usize,
    name: impl Fn(usize) -> &'a str,
) -> Vec<String> {
    if apart.unmarked > 0 {
        return vec![format!(
            "{} of {total} samples share their profile with at most two others. That describes the \
             design, not failed samples, so none is marked: several libraries per person, several \
             tissues or batches? The background should be one comparable library per person; an \
             event that all libraries of a person share can be missed",
            apart.unmarked
        )];
    }
    (apart.groups.iter())
        .map(|g| stands_apart_message(&g.iter().map(|&s| name(s)).collect::<Vec<_>>()))
        .collect()
}

/// Warning for samples (`names`, one to three) whose profile no other sample of the cohort shares.
fn stands_apart_message(names: &[&str]) -> String {
    let (who, model) = if let [one] = names {
        (format!("sample '{one}' stands apart from the cohort"), "it")
    } else {
        let all = names.join("', '");
        let who = format!("samples '{all}' share a profile found in no other sample");
        (who, "them")
    };
    format!(
        "{who}: failed or swapped libraries, another tissue or batch, or far fewer reads than the \
         others? The model can adapt to {model}, so few calls there are not evidence of a normal sample"
    )
}

/// Create the parent directory of `out` and check that `out` can be written, before a cohort is
/// loaded and fitted for minutes.
pub(crate) fn check_output(out: &Path) -> Result<(), CliError> {
    if let Some(parent) = out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| file_err(parent, e))?;
    }
    if out.is_dir() {
        let is_dir = io::Error::new(io::ErrorKind::IsADirectory, "is a directory");
        return Err(file_err(out, is_dir));
    }
    // Removed again when dropped.
    if let Some(probe) = PartialFile::for_output(out).map_err(|e| file_err(out, e))? {
        fs::File::create(probe.path()).map_err(|e| file_err(out, e))?;
    }
    Ok(())
}

/// The path of the extra table `<out><ext>`; `None`, with a note, for a device or stream, which has no
/// name to extend.
#[expect(clippy::print_stderr, reason = "user-facing note")]
pub(crate) fn extra_table(out: &Path, ext: &str) -> Option<PathBuf> {
    if is_device_path(out) {
        eprintln!(
            "[pulsar::warning] the extra table <out>{ext} is not written for -o {}; give -o a file name to get it",
            out.display()
        );
        return None;
    }
    let mut name = out.as_os_str().to_owned();
    name.push(ext);
    Some(PathBuf::from(name))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extra_tables_extend_file_names_only() {
        let extra = |out: &str| extra_table(Path::new(out), ".aberrant.tsv");
        assert_eq!(extra("a/o.tsv"), Some("a/o.tsv.aberrant.tsv".into()));
        assert!(extra("/dev/shm/o.tsv").is_some());
        assert_eq!((extra("/dev/stdout"), extra("/dev/fd/3")), (None, None));
    }

    #[test]
    fn output_check_creates_parents_and_names_the_failing_path() {
        let dir = std::env::temp_dir().join(format!("pulsar_check_out_{}", std::process::id()));
        let out = dir.join("a/b/o.tsv");
        assert!(check_output(&out).is_ok());
        assert!(out.parent().is_some_and(Path::is_dir));
        assert!(!out.exists() && !dir.join("a/b/o.tsv.partial").exists());
        // A file where a directory is needed, and a directory where a file is needed.
        assert!(fs::write(dir.join("file"), b"x").is_ok());
        for bad in [dir.join("file/o.tsv"), dir.join("a")] {
            let msg = check_output(&bad)
                .err()
                .map(|e| e.to_string())
                .unwrap_or_default();
            assert!(msg.contains(&dir.display().to_string()), "{bad:?}: {msg}");
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn splice_screen_config_set_and_cli_precedence_with_default_bit_identity() {
        use crate::cmd_splice_screen::parse_splice_screen_args;
        let dir = std::env::temp_dir().join(format!("pulsar_ss_cfg_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let toml = dir.join("cfg.toml");
        let body = "preset = \"sr\"\n[splice_screen]\nmax_fdr = 0.02\nmin_delta_jaccard = 0.18\n\
                    min_coverage = 14\nparalog_ambig_frac = 0.35\nmin_samples = 8\ntop_k = 7\n";
        fs::write(&toml, body).expect("write cfg");
        let sv = |s: &[&str]| s.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();

        let def = parse_splice_screen_args(&sv(&["-o", "out.tsv", "s1=a.tsv"])).expect("def");
        let exp = Fraser2OutlierConfig::default();
        assert_eq!(
            (def.outlier_cfg.min_coverage, def.min_samples),
            (exp.min_coverage, MIN_COHORT)
        );
        assert_eq!(def.outlier_cfg.max_fdr.to_bits(), exp.max_fdr.to_bits());
        assert_eq!(def.paralog_ambig_frac.to_bits(), 0.50_f64.to_bits());

        let ts = toml.to_string_lossy().into_owned();
        let layered = parse_splice_screen_args(&sv(&[
            "--config",
            &ts,
            "--set",
            "splice_screen.max_fdr=0.04",
            "--set",
            "splice_screen.min_samples=6",
            "--min-coverage",
            "12",
            "--paralog-ambig-frac",
            "0.25",
            "-o",
            "out.tsv",
            "s1=a.tsv",
        ]))
        .expect("layered");
        assert_eq!(layered.outlier_cfg.max_fdr.to_bits(), 0.04_f64.to_bits());
        assert_eq!(
            layered.outlier_cfg.min_delta_jaccard.to_bits(),
            0.18_f64.to_bits()
        );
        assert_eq!(
            (layered.outlier_cfg.min_coverage, layered.min_samples),
            (12, 6)
        );
        assert_eq!(layered.paralog_ambig_frac.to_bits(), 0.25_f64.to_bits());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn splice_screen_set_back_to_default_overrides_config_outlier_and_rejects_bad_ranges() {
        use crate::cmd_splice_screen::parse_splice_screen_args;
        let dir = std::env::temp_dir().join(format!("pulsar_ss_ov_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let toml = dir.join("outlier.toml");
        fs::write(
            &toml,
            "[outlier]\nfdr_alpha = 0.01\nmin_coverage = 20\nmin_delta_jaccard = 0.25\n",
        )
        .expect("write outlier toml");
        let sv = |s: &[&str]| s.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
        let ts = toml.to_string_lossy().into_owned();
        let got = parse_splice_screen_args(&sv(&[
            "--config",
            &ts,
            "--set",
            "splice_screen.max_fdr=0.10",
            "--set",
            "splice_screen.min_coverage=10",
            "--set",
            "splice_screen.min_delta_jaccard=0.10",
            "-o",
            "out.tsv",
            "s1=a.tsv",
        ]))
        .expect("override back to defaults");
        assert_eq!(got.outlier_cfg.max_fdr.to_bits(), 0.10_f64.to_bits());
        assert_eq!(got.outlier_cfg.min_coverage, 10);
        assert_eq!(
            got.outlier_cfg.min_delta_jaccard.to_bits(),
            0.10_f64.to_bits()
        );
        for bad in [
            &["-o", "o.tsv", "--min-samples", "0", "a=x.tsv"][..],
            &["-o", "o.tsv", "--paralog-ambig-frac", "1.5", "a=x.tsv"],
            &["-o", "o.tsv", "--max-fdr", "0", "a=x.tsv"],
            &["-o", "o.tsv", "--set", "splice_screen.bogus=1", "a=x.tsv"],
            &["-o", "o.tsv", "--set", "splice_screen.max_fdr=0", "a=x.tsv"],
            &["-o", "o.tsv", "--set", "outlier.fdr_alpha=5.0", "a=x.tsv"],
            &[
                "-o",
                "o.tsv",
                "--set",
                "outlier.min_delta_jaccard=2.0",
                "a=x.tsv",
            ],
        ] {
            assert!(parse_splice_screen_args(&sv(bad)).is_err(), "{bad:?}");
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn splice_screen_small_cohort_runs_with_low_min_samples() {
        use crate::cmd_splice_screen::{execute_splice_screen, parse_splice_screen_args};
        let dir = std::env::temp_dir().join(format!("pulsar_ss_small_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let hdr = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard\tn_split_ambiguous\n";
        let mut argv = vec![
            "--null".to_owned(),
            "loo-bb".to_owned(),
            "--min-samples".to_owned(),
            "5".to_owned(),
            "--min-coverage".to_owned(),
            "5".to_owned(),
            "-o".to_owned(),
            dir.join("screen.tsv").display().to_string(),
        ];
        for i in 0..5usize {
            let p = dir.join(format!("s{i}.fraser.tsv"));
            let (split, ud) = if i == 0 { (2, 28) } else { (30, 2) };
            fs::write(
                &p,
                format!("{hdr}chr1\t100\t200\t+\t{split}\t{ud}\t0\t0.5\t0\n"),
            )
            .expect("write fraser");
            argv.push(format!("S{i}={}", p.display()));
        }
        let cli = parse_splice_screen_args(&argv).expect("parse small cohort");
        execute_splice_screen(&cli).expect("run small cohort with --min-samples 5");
        assert!(dir.join("screen.tsv").exists());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn outrider_config_set_and_min_samples_precedence_and_small_cohort_run() {
        use crate::cmd_outrider::{execute_outrider, parse_outrider_args};
        use std::fmt::Write as _;
        let dir = std::env::temp_dir().join(format!("pulsar_or_cfg_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let toml = dir.join("cfg.toml");
        fs::write(
            &toml,
            "[outlier]\nfdr_alpha = 0.02\nmin_coverage = 7\n[splice_screen]\nmin_samples = 6\n",
        )
        .expect("write cfg");
        let sv = |s: &[&str]| s.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
        let toml_s = toml.to_string_lossy().into_owned();

        let def = parse_outrider_args(&sv(&["-o", "out.tsv", "a=a.tsv"])).expect("def");
        assert_eq!(def.cfg.max_fdr.to_bits(), 0.05_f64.to_bits());
        assert_eq!(def.cfg.min_median_count.to_bits(), 10.0_f64.to_bits());
        assert_eq!(def.min_samples, MIN_COHORT);

        let layered = parse_outrider_args(&sv(&[
            "--config",
            &toml_s,
            "--set",
            "outlier.fdr_alpha=0.03",
            "--set",
            "splice_screen.min_samples=5",
            "--min-median-count",
            "4",
            "-o",
            "out.tsv",
            "a=a.tsv",
        ]))
        .expect("layered");
        assert_eq!(layered.cfg.max_fdr.to_bits(), 0.03_f64.to_bits());
        assert_eq!(layered.cfg.min_median_count.to_bits(), 4.0_f64.to_bits());
        assert_eq!(layered.min_samples, 5);
        assert!(
            parse_outrider_args(&sv(&["-o", "o.tsv", "--min-samples", "0", "a=x.tsv"])).is_err()
        );

        // End-to-end outrider run on 6 samples with --min-samples 6 succeeds (warns on stderr).
        let hdr = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";
        let out = dir.join("out.tsv");
        let mut argv = vec![
            "--null".to_owned(),
            "t".to_owned(),
            "--min-samples".to_owned(),
            "6".to_owned(),
            "-o".to_owned(),
            out.display().to_string(),
        ];
        for s in 0..6usize {
            let mut body = String::from(hdr);
            for g in 0..3usize {
                let cnt = if s == 0 && g == 0 { 2 } else { 100 + s + g };
                let _ = writeln!(body, "G{g}\tSYM{g}\tchr1\t+\t{cnt}\t10.0\tNA");
            }
            let p = dir.join(format!("S{s}.tsv"));
            fs::write(&p, body).expect("write genes");
            argv.push(format!("S{s}={}", p.display()));
        }
        let parsed = parse_outrider_args(&argv).expect("parse 6-sample outrider");
        execute_outrider(&parsed).expect("execute 6-sample outrider with --min-samples 6");
        assert!(out.exists());
        let _ = fs::remove_dir_all(&dir);
    }
}
