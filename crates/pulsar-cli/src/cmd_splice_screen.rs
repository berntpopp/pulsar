//! `pulsar splice-screen`: cohort aberrant-splicing screen over per-sample `--out-fraser` tables.
//! Gates by cohort size `N` (reported + `--panel` samples; H14 calibration, `results/v0.20_splice_screen.md`):
//! `N >= 100` FDR calls (per-sample BY under bb-ae, pooled BH under loo-bb), `25 <= N < 100` top-k
//! ranks per sample (not calls), `N < 25` refused.
//! The default null (`--null bb-ae`, #363) is the cohort beta-binomial autoencoder of
//! `pulsar_core::splicing_ae` (per-sample BY by default, `--fdr-method bh`; `--latent-q`);
//! `--null loo-bb` keeps the v0.22 leave-one-out beta-binomial null (pooled BH).

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{
    CohortScreen, Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig,
    intron_jaccard_denom, recompute_cohort_beta_binomial,
};
use pulsar_core::splicing_ae_panel::{
    PanelInterval, PanelTsvOpts, format_panel_tsv, parse_gene_panel_bed, screen_gene_panel,
};
use pulsar_core::splicing_ae_screen::SpliceAeConfig;
use pulsar_io::partial_file::write_output;

use crate::cmd_outrider::samplesheet::{check_unique_paths, load_samplesheet, parse_sample_spec};
#[cfg(test)]
use crate::cohort_out::MIN_COHORT;
use crate::cohort_out::{
    check_min_samples, check_output, check_unique_names, extra_table, file_err, load_cohort_config,
    next_number, splice_screen_outlier_cfg, warn_low_min_samples,
};
use crate::{CliError, next_arg_path, next_parsed};

#[path = "cmd_splice_screen_ae.rs"]
mod ae;
#[path = "cmd_splice_screen_gene.rs"]
mod gene;
#[path = "cmd_splice_screen_input.rs"]
mod input;
#[path = "cmd_splice_screen_write.rs"]
mod write;
use ae::{bb_ae_opts, bb_ae_prepare, bb_ae_write};
use gene::{GeneCollector, GeneScreenOpts, build_gene_index, collect_loo_genes, load_gtf_models};
#[cfg(test)]
use input::load_cohort;
use input::load_cohort_with_frac_and_protocol;
use write::{RowFmt, ScreenOut, with_output_err, write_all};

/// Smallest cohort whose FDR calls are calibrated (H14 on the LOO null: calls inflate below 100).
const MIN_CALL_N: usize = 100;
/// Samples with more calls than this are flagged `FAIL` in `<out>.samples.tsv`.
const QC_MAX_CALLS: usize = 50;
/// Samples scored per `--all` write batch: one batch's cells are held at a time (~0.13 GB per
/// sample at 2.6 M cells) and each batch re-gathers every junction (~25 s at N = 100).
const ALL_BATCH: usize = 16;

/// Output mode chosen from the cohort size.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    Calls,
    Rank,
}

/// Parsed `pulsar splice-screen` arguments (kept stable for `cmd_splice_screen_input`).
pub(crate) struct SpliceScreenArgs {
    samples: Vec<(String, PathBuf)>,
    panel: Vec<(String, PathBuf)>,
    out: PathBuf,
    top_k: usize,
    /// `--all`: write every tested cell with its `padj_fdr` (no FDR, `|dJ|` or top-k cut).
    all: bool,
    /// `--null bb-ae` (default) options; `None` = `--null loo-bb`, the LOO beta-binomial null.
    bb_ae: Option<SpliceAeConfig>,
}

/// Top-level `pulsar splice-screen` CLI options including optional `--gtf` gene aggregation
/// and layered threshold overrides.
pub(crate) struct SpliceScreenCli {
    pub(super) args: SpliceScreenArgs,
    pub(super) gtf: Option<PathBuf>,
    pub(super) gene_panel: Option<PathBuf>,
    pub(super) outlier_cfg: Fraser2OutlierConfig,
    pub(super) paralog_ambig_frac: f64,
    pub(super) min_samples: usize,
    pub(super) allow_mixed_protocol: bool,
}

impl SpliceScreenArgs {
    /// Name of cohort sample `s`: reported samples first, then the panel.
    fn name(&self, s: usize) -> &str {
        (self.samples.iter().chain(&self.panel).nth(s)).map_or("?", |x| x.0.as_str())
    }
}

fn sample_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    parse_sample_spec(spec, "fraser.tsv")
}

/// Explicit CLI threshold overrides collected before resolving layered config.
#[derive(Default)]
struct ScreenOverrides {
    configs: Vec<PathBuf>,
    sets: Vec<String>,
    sheets: Vec<PathBuf>,
    gtf: Option<PathBuf>,
    gene_panel: Option<PathBuf>,
    top_k: Option<usize>,
    max_fdr: Option<f64>,
    min_delta_jaccard: Option<f64>,
    min_coverage: Option<u32>,
    paralog_ambig_frac: Option<f64>,
    min_samples: Option<usize>,
}

fn parse_screen_override_flag(
    args: &[String],
    idx: &mut usize,
    ov: &mut ScreenOverrides,
) -> Result<bool, CliError> {
    let flag = args[*idx].as_str();
    match flag {
        "--config" => ov.configs.push(next_arg_path(args, idx, flag)?),
        "--set" => ov.sets.push(next_parsed(args, idx, flag)?),
        "--gtf" => ov.gtf = Some(next_arg_path(args, idx, flag)?),
        "--gene-panel" => ov.gene_panel = Some(next_arg_path(args, idx, flag)?),
        "--top-k" => ov.top_k = Some(next_parsed(args, idx, flag)?),
        "--max-fdr" => {
            let range = ("> 0 and <= 1", (|v| v > 0.0 && v <= 1.0) as fn(f64) -> bool);
            ov.max_fdr = Some(next_number(args, idx, flag, range)?);
        }
        "--min-delta-jaccard" => {
            let range = (
                "in [0, 1]",
                (|v| (0.0..=1.0).contains(&v)) as fn(f64) -> bool,
            );
            ov.min_delta_jaccard = Some(next_number(args, idx, flag, range)?);
        }
        "--min-coverage" => ov.min_coverage = Some(next_parsed(args, idx, flag)?),
        "--paralog-ambig-frac" => {
            let range = (
                "in [0, 1]",
                (|v| (0.0..=1.0).contains(&v)) as fn(f64) -> bool,
            );
            ov.paralog_ambig_frac = Some(next_number(args, idx, flag, range)?);
        }
        "--min-samples" => ov.min_samples = Some(check_min_samples(next_parsed(args, idx, flag)?)?),
        _ => return Ok(false),
    }
    Ok(true)
}

fn resolve_screen_thresholds(
    ov: &ScreenOverrides,
) -> Result<(Fraser2OutlierConfig, f64, usize, usize), CliError> {
    let (pcfg, exp) = load_cohort_config(&ov.configs, &ov.sets, true)?;
    let mut outlier_cfg = splice_screen_outlier_cfg(&pcfg, exp);
    if let Some(v) = ov.max_fdr {
        outlier_cfg.max_fdr = v;
    }
    if let Some(v) = ov.min_delta_jaccard {
        outlier_cfg.min_delta_jaccard = v;
    }
    if let Some(v) = ov.min_coverage {
        outlier_cfg.min_coverage = v;
    }
    if !(outlier_cfg.max_fdr.is_finite() && outlier_cfg.max_fdr > 0.0 && outlier_cfg.max_fdr <= 1.0)
    {
        return Err(CliError::InvalidArgs(format!(
            "max_fdr must be > 0 and <= 1 (got {})",
            outlier_cfg.max_fdr
        )));
    }
    if !(outlier_cfg.min_delta_jaccard.is_finite()
        && (0.0..=1.0).contains(&outlier_cfg.min_delta_jaccard))
    {
        return Err(CliError::InvalidArgs(format!(
            "min_delta_jaccard must be in [0, 1] (got {})",
            outlier_cfg.min_delta_jaccard
        )));
    }
    let paralog_ambig_frac = ov
        .paralog_ambig_frac
        .unwrap_or(pcfg.splice_screen.paralog_ambig_frac);
    let min_samples = check_min_samples(ov.min_samples.unwrap_or(pcfg.splice_screen.min_samples))?;
    let top_k = ov.top_k.unwrap_or(pcfg.splice_screen.top_k);
    Ok((outlier_cfg, paralog_ambig_frac, min_samples, top_k))
}

fn validate_screen_paths(
    samples: &[(String, PathBuf)],
    panel: &[(String, PathBuf)],
    (gtf, gene_panel): (Option<&PathBuf>, Option<&PathBuf>),
    (configs, sheets): (&[PathBuf], &[PathBuf]),
    out: &Path,
) -> Result<(), CliError> {
    if samples.is_empty() {
        return Err(CliError::InvalidArgs(String::from(
            "need >= 1 reported <sample>=<fraser.tsv> and --top-k >= 1",
        )));
    }
    check_unique_names(samples.iter().chain(panel))?;
    if !sheets.is_empty() || !panel.is_empty() {
        check_unique_paths(samples.iter().chain(panel))?;
    }
    let gtf_in = gtf.map(|p| ("--gtf".into(), p.clone()));
    let pan_in = gene_panel.map(|p| ("--gene-panel".into(), p.clone()));
    let cfg_ins: Vec<_> = configs
        .iter()
        .map(|p| ("--config".into(), p.clone()))
        .collect();
    let sht_ins: Vec<_> = sheets
        .iter()
        .map(|p| ("--samplesheet".into(), p.clone()))
        .collect();
    let inputs = samples
        .iter()
        .chain(panel)
        .chain(&gtf_in)
        .chain(&pan_in)
        .chain(&cfg_ins)
        .chain(&sht_ins);
    let exts: &[&str] = match (gtf.is_some(), gene_panel.is_some()) {
        (true, true) => &[".samples.tsv", ".genes.tsv", ".panel.tsv"],
        (true, false) => &[".samples.tsv", ".genes.tsv"],
        (false, true) => &[".samples.tsv", ".panel.tsv"],
        (false, false) => &[".samples.tsv"],
    };
    crate::align_args::check_cohort_paths(inputs, out, exts)
}

fn append_screen_sheet(
    sheet: PathBuf,
    samples: &mut Vec<(String, PathBuf)>,
    panel: &mut Vec<(String, PathBuf)>,
    sheets: &mut Vec<PathBuf>,
) -> Result<(), CliError> {
    let (sc, sp) = load_samplesheet(&sheet)?;
    samples.extend(sc);
    panel.extend(sp);
    sheets.push(sheet);
    Ok(())
}

pub(crate) fn parse_splice_screen_args(args: &[String]) -> Result<SpliceScreenCli, CliError> {
    let (mut samples, mut panel, mut out, mut ov) =
        (Vec::new(), Vec::new(), None, ScreenOverrides::default());
    let (mut all, mut allow_mixed, mut null) = (false, false, String::from("bb-ae"));
    let (mut ae, mut fdr, mut idx) = (SpliceAeConfig::default(), None, 0);
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--all" => all = true,
            "--allow-mixed-protocol" => allow_mixed = true,
            "--null" => null = next_parsed(args, &mut idx, flag)?,
            "--latent-q" => ae.latent_q = Some(next_parsed(args, &mut idx, flag)?),
            "--fdr-method" => fdr = Some(next_parsed::<String>(args, &mut idx, flag)?),
            "--panel" => {
                let spec = next_arg_path(args, &mut idx, flag)?;
                panel.push(sample_spec(&spec.to_string_lossy())?);
            }
            "--samplesheet" => {
                let sheet = next_arg_path(args, &mut idx, flag)?;
                append_screen_sheet(sheet, &mut samples, &mut panel, &mut ov.sheets)?;
            }
            _ if parse_screen_override_flag(args, &mut idx, &mut ov)? => {}
            spec if spec.starts_with('-') => {
                return Err(CliError::InvalidArgs(format!(
                    "unknown splice-screen argument '{spec}'"
                )));
            }
            spec => samples.push(sample_spec(spec)?),
        }
        idx += 1;
    }
    let out = out.ok_or_else(|| CliError::InvalidArgs(String::from("missing -o <out.tsv>")))?;
    let (outlier_cfg, paralog_ambig_frac, min_samples, top_k) = resolve_screen_thresholds(&ov)?;
    if top_k == 0 {
        return Err(CliError::InvalidArgs(String::from("--top-k must be >= 1")));
    }
    validate_screen_paths(
        &samples,
        &panel,
        (ov.gtf.as_ref(), ov.gene_panel.as_ref()),
        (&ov.configs, &ov.sheets),
        &out,
    )?;
    let bb_ae = bb_ae_opts(&null, ae, fdr.as_deref())?;
    Ok(SpliceScreenCli {
        args: SpliceScreenArgs {
            samples,
            panel,
            out,
            top_k,
            all,
            bb_ae,
        },
        gtf: ov.gtf,
        gene_panel: ov.gene_panel,
        outlier_cfg,
        paralog_ambig_frac,
        min_samples,
        allow_mixed_protocol: allow_mixed,
    })
}

#[cfg(test)]
pub(crate) fn screen_mode(n: usize) -> Result<Mode, CliError> {
    screen_mode_with_min(n, MIN_COHORT)
}

pub(crate) fn screen_mode_with_min(n: usize, min_samples: usize) -> Result<Mode, CliError> {
    if n < min_samples {
        Err(CliError::InvalidArgs(format!(
            "splice-screen needs >= {min_samples} samples (got {n}); add reference samples with \
             --panel <sample>=<fraser.tsv> (they join the background but are not reported)"
        )))
    } else if n < MIN_CALL_N {
        Ok(Mode::Rank)
    } else {
        Ok(Mode::Calls)
    }
}

#[cfg(test)]
fn screen_cfg(mode: Mode, all: bool) -> Fraser2OutlierConfig {
    screen_cfg_from(Fraser2OutlierConfig::default(), mode, all)
}

fn screen_cfg_from(mut cfg: Fraser2OutlierConfig, mode: Mode, all: bool) -> Fraser2OutlierConfig {
    if all {
        (cfg.max_fdr, cfg.min_delta_jaccard) = (1.0, 0.0);
    } else if mode == Mode::Rank {
        cfg.max_fdr = 1.0; // keep every tested cell passing |dJ|; ranks come from p, not padj
    }
    cfg
}

/// Output order: sample, then `p`, then junction.
fn sort_cells(cells: &mut [Fraser2CohortOutlier]) {
    cells.sort_by(|a, b| {
        a.sample_idx
            .cmp(&b.sample_idx)
            .then(a.p_value.total_cmp(&b.p_value))
            .then(a.row.key.cmp(&b.row.key))
    });
}

/// `--null loo-bb` reported cells: pooled BH-FDR calls, or the `top_k` smallest-`p` cells per
/// sample with `|dJ| >= 0.1`;
/// `top_k = None` keeps every tested cell (the materialised `--all`; the CLI streams it instead).
fn screen(
    cohort: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    n_reported: usize,
    mode: Mode,
    top_k: Option<usize>,
) -> Vec<Fraser2CohortOutlier> {
    let mut cells = recompute_cohort_beta_binomial(cohort, cfg).1;
    cells.retain(|c| c.sample_idx < n_reported);
    sort_cells(&mut cells);
    if let (Mode::Rank, Some(top_k)) = (mode, top_k) {
        let mut seen = vec![0usize; n_reported];
        cells.retain(|c| {
            seen[c.sample_idx] += 1;
            seen[c.sample_idx] <= top_k
        });
    }
    cells
}

/// Data state of a sample from its tested cells and the cohort median: a failed library has nothing
/// to call, which must not read as a clean one.
fn data_state(tested: usize, median: usize) -> Option<&'static str> {
    match tested {
        0 => Some("NO_DATA"),
        t if 2 * t < median => Some("LOW_DATA"),
        _ => None,
    }
}

/// Upper median of the tested cells per sample.
fn median_tested(tested: &[usize]) -> usize {
    let mut sorted = tested.to_vec();
    sorted.sort_unstable();
    sorted.get(sorted.len() >> 1).copied().unwrap_or(0)
}

/// `<out>.samples.tsv`; `tested` covers the whole cohort, reported samples first. Without FDR calls
/// (ranks, `--all`) `calls_per_sample` is `None` and the column is `NA`. `apart`: samples whose
/// profile no other sample shares; the model may have adapted to them.
fn sample_summary(
    names: &[String],
    calls_per_sample: Option<&[usize]>,
    tested: &[usize],
    apart: &[usize],
) -> String {
    let median = median_tested(tested);
    let mut out = String::from("sample\tcalls\tqc\ttested\n");
    for (s, (name, &t)) in names.iter().zip(tested).enumerate() {
        let calls = calls_per_sample.and_then(|c| c.get(s).copied());
        let qc = if calls.is_some_and(|n| n > QC_MAX_CALLS) {
            "FAIL"
        } else if let Some(state) = data_state(t, median) {
            state
        } else if apart.contains(&s) {
            "STANDS_APART"
        } else {
            "PASS"
        };
        let calls = calls.map_or_else(|| String::from("NA"), |n| n.to_string());
        let _ = writeln!(out, "{name}\t{calls}\t{qc}\t{t}");
    }
    out
}

/// Name reported samples with too little data.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
fn warn_untestable(samples: &[(String, PathBuf)], tested: &[usize]) {
    let median = median_tested(tested);
    for ((name, _), &t) in samples.iter().zip(tested) {
        if let Some(state) = data_state(t, median) {
            eprintln!(
                "pulsar splice-screen: warning: sample '{name}' is {state}: {t} tested cells \
                 (cohort median {median}); missing calls are not evidence of normal splicing"
            );
        }
    }
}

/// Samples (reported, then panel) without a single cell deep enough to be tested.
fn no_data_names<'a>(
    cohort: &[Vec<Fraser2JaccardRow>],
    a: &'a SpliceScreenArgs,
    min_coverage: u32,
) -> Vec<&'a str> {
    (a.samples.iter().chain(&a.panel).zip(cohort))
        .filter(|(_, rows)| rows.iter().all(|r| intron_jaccard_denom(r) < min_coverage))
        .map(|(s, _)| s.0.as_str())
        .collect()
}

/// The output mode for the samples that are `comparable`, i.e. have tested junctions in common with
/// the cohort: the others (empty tables, another contig naming, a hopelessly shallow library) add
/// nothing to the background and do not count.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
fn usable_mode(
    comparable: &[bool],
    a: &SpliceScreenArgs,
    min_samples: usize,
) -> Result<Mode, CliError> {
    let left_out: Vec<&str> = (comparable.iter().enumerate())
        .filter(|(_, ok)| !**ok)
        .map(|(s, _)| a.name(s))
        .collect();
    let total = comparable.len();
    if left_out.is_empty() {
        return screen_mode_with_min(total, min_samples);
    }
    let what = format!(
        "{} of {total} samples have no testable junction in common with the cohort (no reads, or \
         other contig names?) and do not count towards the cohort size: {}",
        left_out.len(),
        left_out.join(", ")
    );
    let mode = screen_mode_with_min(total - left_out.len(), min_samples)
        .map_err(|e| CliError::InvalidArgs(format!("{e}; {what}")))?;
    eprintln!("pulsar splice-screen: warning: {what}");
    Ok(mode)
}

/// Refuse a cohort that is too small without its empty tables before a model is fitted.
fn check_samples_with_data(
    cohort: &[Vec<Fraser2JaccardRow>],
    a: &SpliceScreenArgs,
    min_coverage: u32,
    min_samples: usize,
) -> Result<(), CliError> {
    let empty = no_data_names(cohort, a, min_coverage);
    let list = empty.join(", ");
    screen_mode_with_min(cohort.len() - empty.len(), min_samples)
        .map(|_| ())
        .map_err(|e| {
            CliError::InvalidArgs(format!(
                "{e}; {} of {} samples have no data: {list}",
                empty.len(),
                cohort.len()
            ))
        })
}

fn write_loo_non_all(
    cohort: &[Vec<Fraser2JaccardRow>],
    loo: Option<&CohortScreen<'_>>,
    a: &SpliceScreenArgs,
    (cfg, mode): (&Fraser2OutlierConfig, Mode),
    out: &mut ScreenOut<'_, '_, '_>,
) -> std::io::Result<Vec<usize>> {
    if let (Some(sc), Some(g)) = (loo, out.gene.as_deref_mut()) {
        collect_loo_genes(sc, a.samples.len(), ALL_BATCH, g);
    }
    let mut per_sample = vec![0usize; a.samples.len()];
    let cells = screen(cohort, cfg, a.samples.len(), mode, Some(a.top_k));
    for c in &cells {
        per_sample[c.sample_idx] += 1;
        out.fmt.row(out.w, c, per_sample[c.sample_idx])?;
    }
    Ok(per_sample)
}

fn write_extra_tables(
    a: &SpliceScreenArgs,
    (mode, chroms, cohort): (Mode, &[String], &[Vec<Fraser2JaccardRow>]),
    (per_sample, tested, apart): (&[usize], &[usize], &[usize]),
    (gene, panel): (
        Option<&GeneCollector<'_>>,
        Option<(&[PanelInterval], Fraser2OutlierConfig)>,
    ),
) -> Result<(), CliError> {
    let names: Vec<String> = a.samples.iter().map(|s| s.0.clone()).collect();
    if let Some(path) = extra_table(&a.out, ".samples.tsv") {
        let calls = (mode == Mode::Calls && !a.all).then_some(per_sample);
        write_output(&path, sample_summary(&names, calls, tested, apart))
            .map_err(|e| file_err(&path, e))?;
    }
    if let Some(g) = gene
        && let Some(path) = extra_table(&a.out, ".genes.tsv")
    {
        write_output(&path, g.format_tsv(&a.samples, chroms)).map_err(|e| file_err(&path, e))?;
    }
    if let Some((ivs, cfg)) = panel
        && let Some(path) = extra_table(&a.out, ".panel.tsv")
    {
        let opts = PanelTsvOpts {
            cfg,
            calls_mode: mode == Mode::Calls,
            top_k: a.top_k,
            all: a.all,
        };
        let res = screen_gene_panel(cohort, chroms, ivs, &cfg, (names.len(), None));
        write_output(&path, format_panel_tsv(&res, &names, chroms, opts))
            .map_err(|e| file_err(&path, e))?;
    }
    Ok(())
}

fn write_screen_main(
    cli: &SpliceScreenCli,
    cohort: &[Vec<Fraser2JaccardRow>],
    ae_prep: Option<&(
        SpliceAeConfig,
        pulsar_core::splicing_ae_screen::PreparedBbAe<'_>,
    )>,
    loo_screen: Option<&CohortScreen<'_>>,
    (cfg, mode, fmt, gene): (
        &Fraser2OutlierConfig,
        Mode,
        &RowFmt<'_>,
        Option<&mut GeneCollector<'_>>,
    ),
) -> Result<Vec<usize>, CliError> {
    let a = &cli.args;
    with_output_err(
        &a.out,
        |e| file_err(&a.out, e),
        |w| {
            fmt.header(w).map_err(|e| file_err(&a.out, e))?;
            let mut out = ScreenOut { fmt, w, gene };
            let per = if let Some((ae, prep)) = ae_prep {
                bb_ae_write(prep, a, ae, (cfg, mode), &mut out).map_err(|e| file_err(&a.out, e))?
            } else if a.all {
                write_all(cohort, cfg, &mut out, ALL_BATCH).map_err(|e| file_err(&a.out, e))?;
                vec![0usize; a.samples.len()]
            } else {
                write_loo_non_all(cohort, loo_screen, a, (cfg, mode), &mut out)
                    .map_err(|e| file_err(&a.out, e))?
            };
            if let (Some(gtf), Some(g)) = (cli.gtf.as_deref(), out.gene.as_deref()) {
                g.check_matched(gtf)?;
            }
            Ok(per)
        },
    )
}

fn load_panel_bed(p: &Path) -> Result<Vec<PanelInterval>, CliError> {
    parse_gene_panel_bed(&fs::read_to_string(p).map_err(|e| file_err(p, e))?)
        .map_err(|e| CliError::InvalidArgs(format!("--gene-panel {}: {e}", p.display())))
}

pub(crate) fn execute_splice_screen(cli: &SpliceScreenCli) -> Result<(), CliError> {
    let a = &cli.args;
    let total_samples = a.samples.len() + a.panel.len();
    screen_mode_with_min(total_samples, cli.min_samples)?;
    warn_low_min_samples("splice-screen", cli.min_samples, total_samples);
    check_output(&a.out)?;
    let gtf_models = cli.gtf.as_deref().map(load_gtf_models).transpose()?;
    let panel_ivs = cli.gene_panel.as_deref().map(load_panel_bed).transpose()?;
    let (cohort, chroms) =
        load_cohort_with_frac_and_protocol(a, cli.paralog_ambig_frac, cli.allow_mixed_protocol)?;
    check_samples_with_data(&cohort, a, cli.outlier_cfg.min_coverage, cli.min_samples)?;
    let gene_idx = cli
        .gtf
        .as_deref()
        .zip(gtf_models.as_deref())
        .map(|(p, m)| build_gene_index(p, m, &chroms))
        .transpose()?;
    // Fit before opening outputs so an untestable cohort or mismatched GTF writes no `.partial`.
    let base_cfg = cli.outlier_cfg;
    let ae_prep = a
        .bb_ae
        .map(|ae| bb_ae_prepare(&ae, &cohort, &base_cfg, a).map(|p| (ae, p)))
        .transpose()?;
    let loo_screen = ae_prep
        .is_none()
        .then(|| CohortScreen::new(&cohort, &base_cfg));
    let (tested, comparable): (Vec<usize>, Vec<bool>) = match &ae_prep {
        Some((_, p)) => p.tested.iter().map(|&t| (t, t > 0)).unzip(),
        None => loo_screen
            .iter()
            .flat_map(CohortScreen::tested_per_sample)
            .unzip(),
    };
    let mode = usable_mode(&comparable, a, cli.min_samples)?;
    let cfg = screen_cfg_from(base_cfg, mode, a.all);
    let fdr = a.bb_ae.map_or(FdrMethod::By, |ae| ae.fdr_method);
    let opts = GeneScreenOpts {
        cfg,
        mode,
        fdr,
        top_k: a.top_k,
        all: a.all,
    };
    let mut gene = gene_idx.as_ref().map(|idx| GeneCollector::new(idx, opts));
    let fmt = RowFmt {
        samples: &a.samples,
        chroms: &chroms,
        padj: mode == Mode::Calls || a.all,
    };
    warn_untestable(&a.samples, &tested);
    let out_ctx = (&cfg, mode, &fmt, gene.as_mut());
    let per = write_screen_main(cli, &cohort, ae_prep.as_ref(), loo_screen.as_ref(), out_ctx)?;
    let apart: Vec<usize> = (ae_prep.iter())
        .flat_map(|(_, prep)| prep.standing_apart.groups.iter().flatten().copied())
        .collect();
    let panel = panel_ivs.as_deref().map(|ivs| (ivs, base_cfg));
    write_extra_tables(
        a,
        (mode, &chroms, &cohort),
        (&per, &tested, &apart),
        (gene.as_ref(), panel),
    )
}

#[cfg(test)]
#[path = "cmd_splice_screen_tests.rs"]
mod tests;

#[cfg(test)]
#[test]
fn cli_gene_panel_detects_low_cov_and_keeps_main_byte_identical() {
    use pulsar_core::index::rayon::ThreadPoolBuilder as Pool;
    let dir = std::env::temp_dir().join(format!("pulsar_ss_panel_{}", std::process::id()));
    let _ = (fs::remove_dir_all(&dir), fs::create_dir_all(&dir));
    let h = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
    let mut specs = Vec::new();
    for s in 0..100u32 {
        let (sp, u) = if s == 0 { (12, 8) } else { (0, 18) };
        let p = dir.join(format!("S{s:03}.tsv"));
        let j = f64::from(sp) / f64::from(sp + u);
        let row = format!(
            "{h}chr1\t1200\t1500\t+\t60\t20\t0.75\nchr1\t2000\t2500\t+\t{sp}\t{u}\t{j:.6}\n"
        );
        let _ = fs::write(&p, row);
        specs.push(format!("S{s:03}={}", p.display()));
    }
    let bed = dir.join("p.bed");
    let _ = fs::write(&bed, "# panel\nchr1\t1000\t4000\tG1\n");
    for (th, nm, pb) in [(1, "a", None), (1, "b", Some(&bed)), (16, "c", Some(&bed))] {
        let o = dir.join(nm).display().to_string();
        let mut a = vec!["-o".into(), o, "--latent-q".into(), "1".into()];
        if let Some(b) = pb {
            a.extend(["--gene-panel".into(), b.display().to_string()]);
        }
        a.extend_from_slice(&specs[..5]);
        for p in &specs[5..] {
            a.extend(["--panel".into(), p.clone()]);
        }
        let cli = parse_splice_screen_args(&a).expect("parse");
        let pool = Pool::new().num_threads(th).build().expect("p");
        assert!(pool.install(|| execute_splice_screen(&cli)).is_ok());
    }
    let rd = |f| fs::read_to_string(dir.join(f)).expect(f);
    assert!(!dir.join("a.panel.tsv").exists() && rd("a") == rd("b"));
    let p1 = rd("b.panel.tsv");
    assert!(p1 == rd("c.panel.tsv") && p1.contains("S000\tchr1\t2000\t2500\t+\t12\t20\t"));
    assert!(load_panel_bed(&dir.join("no.bed")).is_err());
    let _ = fs::remove_dir_all(&dir);
}
