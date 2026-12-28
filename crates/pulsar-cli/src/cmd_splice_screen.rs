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
#[path = "cmd_splice_screen_input.rs"]
mod input;
#[path = "cmd_splice_screen_write.rs"]
mod write;
use ae::{bb_ae_opts, bb_ae_prepare, bb_ae_write};
use input::load_cohort;
use write::{RowFmt, with_output, write_all};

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

/// Parsed `pulsar splice-screen` arguments.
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

pub(crate) fn parse_splice_screen_args(args: &[String]) -> Result<SpliceScreenArgs, CliError> {
    let (mut samples, mut panel, mut out, mut top_k) = (Vec::new(), Vec::new(), None, 10);
    let (mut all, mut null, mut ae) = (false, String::from("bb-ae"), SpliceAeConfig::default());
    let mut fdr = None;
    let mut idx = 0;
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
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
    let inputs = samples.iter().chain(&panel);
    crate::align_args::check_cohort_paths(inputs, &out, &[".samples.tsv"])?;
    Ok(SpliceScreenArgs {
        samples,
        panel,
        out,
        top_k,
        all,
        bb_ae: bb_ae_opts(&null, ae, fdr.as_deref())?,
    })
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

pub(crate) fn execute_splice_screen(a: &SpliceScreenArgs) -> Result<(), CliError> {
    screen_mode(a.samples.len() + a.panel.len())?;
    check_output(&a.out)?;
    let (cohort, chroms) = load_cohort(a)?;
    check_samples_with_data(&cohort, a)?;
    // The fit and the tested cells do not depend on the output filters. Fitted before the output is
    // opened, so an untestable cohort writes no `.partial`.
    let cfg = Fraser2OutlierConfig::default();
    let ae_prep = a
        .bb_ae
        .map(|ae| bb_ae_prepare(&ae, &cohort, &cfg, a).map(|p| (ae, p)))
        .transpose()?;
    let (tested, comparable): (Vec<usize>, Vec<bool>) = ae_prep.as_ref().map_or_else(
        || {
            (CohortScreen::new(&cohort, &cfg)
                .tested_per_sample()
                .into_iter())
            .unzip()
        },
        |(_, prep)| prep.tested.iter().map(|&t| (t, t > 0)).unzip(),
    );
    let mode = usable_mode(&comparable, a)?;
    let cfg = screen_cfg(mode, a.all);
    let fmt = RowFmt {
        samples: &a.samples,
        chroms: &chroms,
        padj: mode == Mode::Calls || a.all,
    };
    warn_untestable(&a.samples, &tested);
    let per_sample = with_output(&a.out, |w| {
        fmt.header(w)?;
        if let Some((ae, prep)) = &ae_prep {
            return bb_ae_write(prep, a, ae, (&cfg, mode), (&fmt, w));
        }
        let mut per_sample = vec![0usize; a.samples.len()];
        if a.all {
            write_all(&cohort, &cfg, &fmt, w, ALL_BATCH)?;
            return Ok(per_sample);
        }
        let cells = screen(&cohort, &cfg, a.samples.len(), mode, Some(a.top_k));
        for c in &cells {
            per_sample[c.sample_idx] += 1;
            fmt.row(w, c, per_sample[c.sample_idx])?;
        }
        Ok(per_sample)
    })
    .map_err(|e| file_err(&a.out, e))?;
    if let Some(path) = extra_table(&a.out, ".samples.tsv") {
        let names: Vec<String> = a.samples.iter().map(|s| s.0.clone()).collect();
        let calls = (mode == Mode::Calls && !a.all).then_some(per_sample.as_slice());
        let apart: Vec<usize> = (ae_prep.iter())
            .flat_map(|(_, prep)| prep.standing_apart.groups.iter().flatten().copied())
            .collect();
        write_output(&path, sample_summary(&names, calls, &tested, &apart))
            .map_err(|e| file_err(&path, e))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::{fs, io};

    use pulsar_core::quant_outrider::FdrMethod;
    use pulsar_core::splicing::{PackedJunctionKey, SpliceStrand, drop_unsplit_junctions};

    use super::input::parse_fraser_tsv;
    use super::*;

    #[test]
    fn splice_screen_drops_junctions_without_split_reads_in_any_sample() {
        let tsv = |a: u32, b: u32| {
            format!(
                "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
                 chr1\t100\t200\t+\t0\t30\t0.003\nchr1\t300\t400\t+\t{a}\t30\t{b}\n"
            )
        };
        let mut chroms = Vec::new();
        let mut cohort = vec![
            parse_fraser_tsv(&tsv(0, 0), &mut chroms).unwrap_or_default(),
            parse_fraser_tsv(&tsv(5, 0), &mut chroms).unwrap_or_default(),
        ];
        drop_unsplit_junctions(&mut cohort);
        let donors: Vec<Vec<u32>> = cohort
            .iter()
            .map(|rows| rows.iter().map(|r| r.key.donor_pos()).collect())
            .collect();
        assert_eq!(donors, [[300], [300]]);
    }

    #[test]
    fn splice_screen_mode_follows_cohort_size_gates() {
        let err = screen_mode(24).map_err(|e| e.to_string());
        assert!(err.is_err_and(|e| e.contains("--panel")));
        for n in [25, 40, 99] {
            assert_eq!(screen_mode(n).ok(), Some(Mode::Rank), "N = {n}");
        }
        assert_eq!(screen_mode(100).ok(), Some(Mode::Calls));
    }

    #[test]
    fn splice_screen_flags_samples_with_more_than_50_calls() {
        let names = [String::from("a"), String::from("b")];
        let got = sample_summary(&names, Some(&[50, 51]), &[900, 1_000], &[]);
        assert_eq!(
            got,
            "sample\tcalls\tqc\ttested\na\t50\tPASS\t900\nb\t51\tFAIL\t1000\n"
        );
    }

    #[test]
    fn splice_screen_flags_samples_without_enough_tested_cells() {
        let names = ["empty", "half", "ok"].map(String::from);
        // The panel (last three) sets the cohort median of 1000 too.
        let got = sample_summary(
            &names,
            Some(&[0, 1, 2]),
            &[0, 499, 500, 1_000, 1_000, 1_000, 1_000],
            &[],
        );
        assert_eq!(
            got,
            "sample\tcalls\tqc\ttested\nempty\t0\tNO_DATA\t0\nhalf\t1\tLOW_DATA\t499\n\
             ok\t2\tPASS\t500\n"
        );
    }

    #[test]
    fn loo_bb_tested_counts_match_the_tested_cells() {
        let (mut cohort, _) = synthetic_cohort();
        cohort[3].clear();
        let cfg = screen_cfg(Mode::Rank, true);
        let screen = CohortScreen::new(&cohort, &cfg);
        let (total, cells) = screen.cells(0..cohort.len(), 1.0, |c| c.sample_idx);
        let per = screen.tested_per_sample();
        assert_eq!(per.iter().map(|t| t.0).sum::<usize>(), total);
        for (s, &(n, comparable)) in per.iter().enumerate() {
            assert_eq!(n, cells.iter().filter(|&&c| c == s).count(), "sample {s}");
            assert_eq!(comparable, n > 0, "sample {s}");
        }
    }

    #[test]
    fn splice_screen_site_sums_add_junctions_sharing_a_site_across_strands() {
        let tsv = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
                   chr1\t100\t200\t+\t3\t0\t0.5\nchr1\t100\t300\t.\t4\t0\t0.5\n";
        let rows = parse_fraser_tsv(tsv, &mut Vec::new()).unwrap_or_default();
        let sums: Vec<_> = rows
            .iter()
            .map(|r| (r.donor_split_sum, r.acceptor_split_sum))
            .collect();
        assert_eq!(sums, [(7, 3), (7, 4)]);
    }

    #[test]
    fn splice_screen_rejects_unknown_flags_and_empty_sample_specs() {
        let bad = |v: &[&str]| {
            let a: Vec<String> = v.iter().map(|s| (*s).to_owned()).collect();
            parse_splice_screen_args(&a).is_err()
        };
        for case in [
            &["-o", "o.tsv", "--bogus=1", "a=x.tsv"][..],
            &["-o", "o.tsv", "=x.tsv"],
            &["-o", "o.tsv", "a="],
            &["-o", "o.tsv", "a=x.tsv", "--panel", "=y.tsv"],
        ] {
            assert!(bad(case), "{case:?}");
        }
    }

    #[test]
    fn splice_screen_rejects_duplicate_names_empty_cohort_and_zero_top_k() {
        let args = |v: &[&str]| -> Vec<String> { v.iter().map(|s| (*s).to_owned()).collect() };
        let bad = |v: &[&str]| parse_splice_screen_args(&args(v)).is_err();
        assert!(bad(&["-o", "o.tsv", "a=x.tsv", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "--panel", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "--top-k", "0", "a=x.tsv"]));
        assert!(!bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "b=y.tsv"]));
        assert!(bad(&[
            "-o",
            "o.tsv",
            "--null",
            "loo-bb",
            "--latent-q",
            "3",
            "a=x.tsv"
        ]));
        let default = parse_splice_screen_args(&args(&["-o", "o", "--latent-q", "3", "a=x"]));
        assert_eq!(
            default.ok().and_then(|a| a.bb_ae).and_then(|c| c.latent_q),
            Some(3),
            "bb-ae is the default null"
        );
        let loo = parse_splice_screen_args(&args(&["-o", "o", "--null", "loo-bb", "a=x"]));
        assert!(loo.is_ok_and(|a| a.bb_ae.is_none()));
        assert!(bad(&["-o", "o.tsv", "--null", "bb", "a=x.tsv"]));
        assert!(bad(&[
            "-o",
            "o.tsv",
            "--null",
            "bb-ae",
            "--latent-q",
            "0",
            "a=x.tsv"
        ]));
        assert!(bad(&[
            "-o",
            "o.tsv",
            "--null",
            "bb-ae",
            "--fdr-method",
            "x",
            "a=x.tsv"
        ]));
        let ok = parse_splice_screen_args(&args(&[
            "-o",
            "o",
            "--null",
            "bb-ae",
            "--fdr-method",
            "bh",
            "a=x",
        ]));
        let ae = ok.ok().and_then(|a| a.bb_ae);
        assert_eq!(
            ae.map(|c| (c.latent_q, c.fdr_method)),
            Some((None, FdrMethod::Bh))
        );
    }

    /// 30 samples x 40 junctions on 2 contigs (pairs share a donor), LCG counts with ~20 % zero
    /// splits and planted low-split outliers in samples 0-1.
    fn synthetic_cohort() -> (Vec<Vec<Fraser2JaccardRow>>, Vec<String>) {
        let (mut chroms, mut cohort, mut x) = (Vec::new(), Vec::new(), 0x5eed_u64);
        let mut next = |m: u32| {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            u32::try_from((x >> 33) % u64::from(m)).unwrap_or(0)
        };
        for s in 0..30u32 {
            let mut tsv = String::from(
                "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n",
            );
            for j in 0..40u32 {
                let base = if s < 2 && j % 9 == 0 { 0 } else { 30 };
                let split = if next(5) == 0 { 0 } else { base + next(60) };
                let u = next(25);
                let (chrom, don) = (1 + u32::from(j % 5 == 0), 1_000 + (j >> 1) * 1_000);
                let acc = don + 300 + (j % 2) * 200;
                let jac = f64::from(split) / f64::from((split + u).max(1));
                let _ = writeln!(tsv, "chr{chrom}\t{don}\t{acc}\t+\t{split}\t{u}\t{jac:.6}");
            }
            cohort.push(parse_fraser_tsv(&tsv, &mut chroms).unwrap_or_default());
        }
        drop_unsplit_junctions(&mut cohort);
        (cohort, chroms)
    }

    #[test]
    fn splice_screen_streamed_all_equals_materialised_all_bytes() {
        let (cohort, chroms) = synthetic_cohort();
        let samples: Vec<(String, PathBuf)> =
            (0..20).map(|s| (format!("S{s}"), PathBuf::new())).collect();
        let fmt = RowFmt {
            samples: &samples,
            chroms: &chroms,
            padj: true,
        };
        let cfg = screen_cfg(Mode::Rank, true);
        let mut want = Vec::new();
        for c in &screen(&cohort, &cfg, 20, Mode::Rank, None) {
            assert!(fmt.row(&mut want, c, 0).is_ok());
        }
        assert!(want.split(|&b| b == b'\n').count() > 20 * 30);
        for batch in [1, 7, 64] {
            let mut got = Vec::new();
            assert!(write_all(&cohort, &cfg, &fmt, &mut got, batch).is_ok());
            assert!(got == want, "batch {batch}");
        }
    }

    #[test]
    fn splice_screen_gz_output_round_trips() {
        let dir = std::env::temp_dir().join(format!("pulsar_ss_gz_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let path = dir.join("o.tsv.gz");
        assert!(with_output(&path, |w| w.write_all(b"a\tb\n")).is_ok());
        let mut text = String::new();
        let read = fs::File::open(&path).and_then(|f| {
            io::Read::read_to_string(&mut flate2::read::GzDecoder::new(f), &mut text)
        });
        assert!(read.is_ok() && text == "a\tb\n", "{text}");
        let failed = dir.join("failed.tsv");
        assert!(with_output(&failed, |_| Err::<(), _>(io::Error::other("boom"))).is_err());
        let partial = dir.join("failed.tsv.partial");
        assert!(
            !failed.exists() && !partial.exists(),
            "a failed write leaves no output"
        );
        assert!(!dir.join("o.tsv.gz.partial").exists());
        let _ = fs::remove_dir_all(&dir);
    }

    /// The count of ambiguous reads reaches the screen's table; an input without it gives `NA`.
    #[test]
    fn ambiguous_reads_are_passed_on_to_the_table() {
        let old = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
                   chr1\t100\t250\t+\t20\t15\t0.571429\n";
        let new = old
            .replace("jaccard\n", "jaccard\tn_split_ambiguous\n")
            .replace("571429\n", "571429\t7\n");
        let samples = [("S1".to_owned(), PathBuf::new())];
        for (text, want) in [(new.as_str(), "7"), (old, "NA")] {
            let mut chroms = Vec::new();
            let row = parse_fraser_tsv(text, &mut chroms).expect("parse")[0];
            let fmt = RowFmt {
                samples: &samples,
                chroms: &chroms,
                padj: false,
            };
            let cell = Fraser2CohortOutlier {
                sample_idx: 0,
                row,
                total_denom: 35,
                cohort_mean_jaccard: 0.5,
                delta_jaccard: 0.0,
                z_score: 0.0,
                p_value: 1.0,
                padj_fdr: 1.0,
            };
            let mut out = Vec::new();
            fmt.header(&mut out).expect("header");
            fmt.row(&mut out, &cell, 1).expect("row");
            let table = String::from_utf8(out).expect("utf8");
            let last: Vec<_> = table.lines().map(|l| l.rsplit('\t').next()).collect();
            assert_eq!(last, [Some("n_split_ambiguous"), Some(want)]);
        }
    }

    #[test]
    fn fraser_tsv_round_trips_u_donor_u_acceptor_falls_back_and_reads_gz() {
        let key = PackedJunctionKey::new(0, 100, 250, SpliceStrand::Forward).expect("key");
        let outlier = Fraser2CohortOutlier {
            sample_idx: 0,
            row: Fraser2JaccardRow {
                key,
                split_count: 20,
                ambiguous_split: 0,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: 20,
                acceptor_split_sum: 20,
                unsplit_donor: 6,
                unsplit_acceptor: 9,
                jaccard: 20.0 / 35.0,
            },
            total_denom: 35,
            cohort_mean_jaccard: 0.5,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        };
        let contig = pulsar_io::fasta::FastaContig {
            name: "chr1".into(),
            seq: b"ACGT".to_vec(),
        };
        let recs = pulsar_io::ga4gh::build_fraser2_records("S1", &[contig], &[outlier], &[]);
        let tsv = pulsar_io::ga4gh::format_fraser2_tsv(&recs);

        let mut chroms = Vec::new();
        let parsed = parse_fraser_tsv(&tsv, &mut chroms).expect("round-trip parse");
        assert_eq!(
            (parsed[0].unsplit_donor, parsed[0].unsplit_acceptor),
            (6, 9)
        );

        let legacy = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
                      chr1\t100\t250\t+\t20\t15\t0.571429\n";
        let leg = parse_fraser_tsv(legacy, &mut Vec::new()).expect("legacy parse");
        assert_eq!((leg[0].unsplit_donor, leg[0].unsplit_acceptor), (15, 0));

        let dir = std::env::temp_dir().join(format!("pulsar_ss_gz_in_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);
        let gz_p = dir.join("s1.fraser.tsv.gz");
        assert!(with_output(&gz_p, |w| w.write_all(tsv.as_bytes())).is_ok());
        let args = SpliceScreenArgs {
            samples: vec![("S1".into(), gz_p)],
            panel: Vec::new(),
            out: dir.join("out.tsv"),
            top_k: 10,
            all: false,
            bb_ae: None,
        };
        let (cohort, _) = load_cohort(&args).expect("load gzipped fraser tsv");
        assert_eq!(
            (cohort[0][0].unsplit_donor, cohort[0][0].unsplit_acceptor),
            (6, 9)
        );
        let _ = fs::remove_dir_all(&dir);
    }
}
