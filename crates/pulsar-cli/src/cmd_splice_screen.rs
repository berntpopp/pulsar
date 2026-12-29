//! `pulsar splice-screen`: cohort aberrant-splicing screen over per-sample `--out-fraser` tables.
//! Gates by cohort size `N` (reported + `--panel` samples; H14 calibration, `results/v0.20_splice_screen.md`):
//! `N >= 100` FDR calls (per-sample BY under bb-ae, pooled BH under loo-bb), `25 <= N < 100` top-k
//! ranks per sample (not calls), `N < 25` refused.
//! The default null (`--null bb-ae`, #363) is the cohort beta-binomial autoencoder of
//! `pulsar_core::splicing_ae` (per-sample BY by default, `--fdr-method bh`; `--latent-q`);
//! `--null loo-bb` keeps the v0.22 leave-one-out beta-binomial null (pooled BH).

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::PathBuf;

use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{
    CohortScreen, Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig,
    intron_jaccard_denom, recompute_cohort_beta_binomial,
};
use pulsar_core::splicing_ae_screen::SpliceAeConfig;
use pulsar_io::partial_file::write_output;

use crate::cohort_out::{MIN_COHORT, check_output, extra_table, file_err};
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
use input::load_cohort;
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

/// Top-level `pulsar splice-screen` CLI options including optional `--gtf` gene aggregation.
pub(crate) struct SpliceScreenCli {
    pub(super) args: SpliceScreenArgs,
    pub(super) gtf: Option<PathBuf>,
}

impl SpliceScreenArgs {
    /// Name of cohort sample `s`: reported samples first, then the panel.
    fn name(&self, s: usize) -> &str {
        (self.samples.iter().chain(&self.panel).nth(s)).map_or("?", |x| x.0.as_str())
    }
}

fn sample_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    let (name, path) = spec.split_once('=').ok_or_else(|| {
        CliError::InvalidArgs(format!("expected <sample>=<fraser.tsv>, got '{spec}'"))
    })?;
    if name.is_empty() || path.is_empty() {
        return Err(CliError::InvalidArgs(format!(
            "expected non-empty <sample>=<fraser.tsv>, got '{spec}'"
        )));
    }
    Ok((name.to_owned(), PathBuf::from(path)))
}

pub(crate) fn parse_splice_screen_args(args: &[String]) -> Result<SpliceScreenCli, CliError> {
    let (mut samples, mut panel, mut out, mut top_k) = (Vec::new(), Vec::new(), None, 10);
    let (mut all, mut null, mut ae) = (false, String::from("bb-ae"), SpliceAeConfig::default());
    let (mut fdr, mut gtf, mut idx) = (None, None, 0);
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--gtf" => gtf = Some(next_arg_path(args, &mut idx, flag)?),
            "--top-k" => top_k = next_parsed(args, &mut idx, flag)?,
            "--all" => all = true,
            "--null" => null = next_parsed(args, &mut idx, flag)?,
            "--latent-q" => ae.latent_q = Some(next_parsed(args, &mut idx, flag)?),
            "--fdr-method" => fdr = Some(next_parsed::<String>(args, &mut idx, flag)?),
            "--panel" => {
                let spec = next_arg_path(args, &mut idx, flag)?;
                panel.push(sample_spec(&spec.to_string_lossy())?);
            }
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
    let invalid = |m: String| Err(CliError::InvalidArgs(m));
    if samples.is_empty() || top_k == 0 {
        return invalid(String::from(
            "need >= 1 reported <sample>=<fraser.tsv> and --top-k >= 1",
        ));
    }
    let mut names = BTreeSet::new();
    if let Some((dup, _)) = samples.iter().chain(&panel).find(|(n, _)| !names.insert(n)) {
        return invalid(format!("duplicate sample name '{dup}'"));
    }
    let gtf_in = gtf.as_ref().map(|p| (String::from("--gtf"), p.clone()));
    let inputs = samples.iter().chain(&panel).chain(&gtf_in);
    let exts: &[&str] = if gtf.is_some() {
        &[".samples.tsv", ".genes.tsv"]
    } else {
        &[".samples.tsv"]
    };
    crate::align_args::check_cohort_paths(inputs, &out, exts)?;
    let args = SpliceScreenArgs {
        samples,
        panel,
        out,
        top_k,
        all,
        bb_ae: bb_ae_opts(&null, ae, fdr.as_deref())?,
    };
    Ok(SpliceScreenCli { args, gtf })
}

pub(crate) fn screen_mode(n: usize) -> Result<Mode, CliError> {
    match n {
        0..MIN_COHORT => Err(CliError::InvalidArgs(format!(
            "splice-screen needs >= {MIN_COHORT} samples (got {n}); add reference samples with \
             --panel <sample>=<fraser.tsv> (they join the background but are not reported)"
        ))),
        MIN_COHORT..MIN_CALL_N => Ok(Mode::Rank),
        _ => Ok(Mode::Calls),
    }
}

fn screen_cfg(mode: Mode, all: bool) -> Fraser2OutlierConfig {
    let mut cfg = Fraser2OutlierConfig::default();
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
fn no_data_names<'a>(cohort: &[Vec<Fraser2JaccardRow>], a: &'a SpliceScreenArgs) -> Vec<&'a str> {
    let min = Fraser2OutlierConfig::default().min_coverage;
    (a.samples.iter().chain(&a.panel).zip(cohort))
        .filter(|(_, rows)| rows.iter().all(|r| intron_jaccard_denom(r) < min))
        .map(|(s, _)| s.0.as_str())
        .collect()
}

/// The output mode for the samples that are `comparable`, i.e. have tested junctions in common with
/// the cohort: the others (empty tables, another contig naming, a hopelessly shallow library) add
/// nothing to the background and do not count.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
fn usable_mode(comparable: &[bool], a: &SpliceScreenArgs) -> Result<Mode, CliError> {
    let left_out: Vec<&str> = (comparable.iter().enumerate())
        .filter(|(_, ok)| !**ok)
        .map(|(s, _)| a.name(s))
        .collect();
    let total = comparable.len();
    if left_out.is_empty() {
        return screen_mode(total);
    }
    let what = format!(
        "{} of {total} samples have no testable junction in common with the cohort (no reads, or \
         other contig names?) and do not count towards the cohort size: {}",
        left_out.len(),
        left_out.join(", ")
    );
    let mode = screen_mode(total - left_out.len())
        .map_err(|e| CliError::InvalidArgs(format!("{e}; {what}")))?;
    eprintln!("pulsar splice-screen: warning: {what}");
    Ok(mode)
}

/// Refuse a cohort that is too small without its empty tables before a model is fitted.
fn check_samples_with_data(
    cohort: &[Vec<Fraser2JaccardRow>],
    a: &SpliceScreenArgs,
) -> Result<(), CliError> {
    let empty = no_data_names(cohort, a);
    let list = empty.join(", ");
    screen_mode(cohort.len() - empty.len())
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
    (mode, chroms): (Mode, &[String]),
    (per_sample, tested, apart): (&[usize], &[usize], &[usize]),
    gene: Option<&GeneCollector<'_>>,
) -> Result<(), CliError> {
    if let Some(path) = extra_table(&a.out, ".samples.tsv") {
        let names: Vec<String> = a.samples.iter().map(|s| s.0.clone()).collect();
        let calls = (mode == Mode::Calls && !a.all).then_some(per_sample);
        write_output(&path, sample_summary(&names, calls, tested, apart))
            .map_err(|e| file_err(&path, e))?;
    }
    if let Some(g) = gene
        && let Some(path) = extra_table(&a.out, ".genes.tsv")
    {
        write_output(&path, g.format_tsv(&a.samples, chroms)).map_err(|e| file_err(&path, e))?;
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

pub(crate) fn execute_splice_screen(cli: &SpliceScreenCli) -> Result<(), CliError> {
    let a = &cli.args;
    screen_mode(a.samples.len() + a.panel.len())?;
    check_output(&a.out)?;
    let gtf_models = cli.gtf.as_deref().map(load_gtf_models).transpose()?;
    let (cohort, chroms) = load_cohort(a)?;
    check_samples_with_data(&cohort, a)?;
    let gene_idx = cli
        .gtf
        .as_deref()
        .zip(gtf_models.as_deref())
        .map(|(p, m)| build_gene_index(p, m, &chroms))
        .transpose()?;
    // Fit before opening outputs so an untestable cohort or mismatched GTF writes no `.partial`.
    let cfg = Fraser2OutlierConfig::default();
    let ae_prep = a
        .bb_ae
        .map(|ae| bb_ae_prepare(&ae, &cohort, &cfg, a).map(|p| (ae, p)))
        .transpose()?;
    let loo_screen = ae_prep.is_none().then(|| CohortScreen::new(&cohort, &cfg));
    let (tested, comparable): (Vec<usize>, Vec<bool>) = ae_prep.as_ref().map_or_else(
        || {
            loo_screen
                .iter()
                .flat_map(CohortScreen::tested_per_sample)
                .unzip()
        },
        |(_, prep)| prep.tested.iter().map(|&t| (t, t > 0)).unzip(),
    );
    let mode = usable_mode(&comparable, a)?;
    let cfg = screen_cfg(mode, a.all);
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
    write_extra_tables(a, (mode, &chroms), (&per, &tested, &apart), gene.as_ref())
}

#[cfg(test)]
#[path = "cmd_splice_screen_tests.rs"]
mod tests;
