//! `pulsar splice-screen`: cohort aberrant-splicing screen (`pulsar_core::splicing`
//! `recompute_cohort_beta_binomial`, the H14 "Rust default") over per-sample `--out-fraser` tables.
//! Gates by cohort size `N` (reported + `--panel` samples; H14 calibration, `results/v0.20_splice_screen.md`):
//! `N >= 100` BH-FDR calls, `25 <= N < 100` top-k ranks per sample (not calls), `N < 25` refused.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    drop_unsplit_junctions, recompute_cohort_beta_binomial,
};

use crate::{CliError, next_arg_path, next_parsed};

/// Smallest cohort (reported + panel) that gets any output; below it the null is uncalibrated.
const MIN_RANK_N: usize = 25;
/// Smallest cohort whose BH-FDR calls are calibrated (H14: default calls inflate below 100).
const MIN_CALL_N: usize = 100;
/// Samples with more calls than this are flagged `FAIL` in `<out>.samples.tsv`.
const QC_MAX_CALLS: usize = 50;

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
}

fn sample_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    let (name, path) = spec.split_once('=').ok_or_else(|| {
        CliError::InvalidArgs(format!("expected <sample>=<fraser.tsv>, got '{spec}'"))
    })?;
    Ok((name.to_owned(), PathBuf::from(path)))
}

pub(crate) fn parse_splice_screen_args(args: &[String]) -> Result<SpliceScreenArgs, CliError> {
    let (mut samples, mut panel, mut out, mut top_k) = (Vec::new(), Vec::new(), None, 10);
    let mut all = false;
    let mut idx = 0;
    while idx < args.len() {
        let flag = args[idx].as_str();
        match flag {
            "-o" | "--out" => out = Some(next_arg_path(args, &mut idx, flag)?),
            "--top-k" => top_k = next_parsed(args, &mut idx, flag)?,
            "--all" => all = true,
            "--panel" => {
                let spec = next_arg_path(args, &mut idx, flag)?;
                panel.push(sample_spec(&spec.to_string_lossy())?);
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
    Ok(SpliceScreenArgs {
        samples,
        panel,
        out,
        top_k,
        all,
    })
}

pub(crate) fn screen_mode(n: usize) -> Result<Mode, CliError> {
    match n {
        0..MIN_RANK_N => Err(CliError::InvalidArgs(format!(
            "splice-screen needs >= {MIN_RANK_N} samples (got {n}); add reference samples with \
             --panel <sample>=<fraser.tsv> (they join the background but are not reported)"
        ))),
        MIN_RANK_N..MIN_CALL_N => Ok(Mode::Rank),
        _ => Ok(Mode::Calls),
    }
}

type Site = (u8, u32);

/// One `--out-fraser` table as screen rows; site split sums are rebuilt from the sample's rows
/// (the file has no per-site columns) and `u_nonsplit` goes to the donor side, as in H14.
fn parse_fraser_tsv(
    text: &str,
    chroms: &mut Vec<String>,
) -> Result<Vec<Fraser2JaccardRow>, CliError> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let col = |name: &str| {
        head.iter()
            .position(|h| *h == name)
            .ok_or_else(|| CliError::InvalidArgs(format!("fraser table lacks column '{name}'")))
    };
    let cols = [
        col("chrom")?,
        col("donor_0b")?,
        col("acceptor_0b")?,
        col("strand")?,
        col("n_split")?,
        col("u_nonsplit")?,
        col("jaccard")?,
    ];
    let mut rows = Vec::new();
    for line in lines.filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| f.get(cols[i]).copied().unwrap_or_default();
        let bad = |what: &str| CliError::InvalidArgs(format!("bad {what} in fraser row '{line}'"));
        let chrom = chroms.iter().position(|c| c == get(0)).unwrap_or_else(|| {
            chroms.push(get(0).to_owned());
            chroms.len() - 1
        });
        let strand = match get(3) {
            "+" => SpliceStrand::Forward,
            "-" => SpliceStrand::Reverse,
            _ => SpliceStrand::Unknown,
        };
        let chrom = u8::try_from(chrom).map_err(|_| bad("chrom (more than 256 contigs)"))?;
        let num = |i: usize, what: &str| get(i).parse::<u32>().map_err(|_| bad(what));
        let key =
            PackedJunctionKey::new(chrom, num(1, "donor_0b")?, num(2, "acceptor_0b")?, strand)
                .ok_or_else(|| bad("junction coordinates"))?;
        rows.push(Fraser2JaccardRow {
            key,
            split_count: num(4, "n_split")?,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: 0,
            acceptor_split_sum: 0,
            unsplit_donor: num(5, "u_nonsplit")?,
            unsplit_acceptor: 0,
            jaccard: get(6).parse().map_err(|_| bad("jaccard"))?,
        });
    }
    rows.sort_unstable_by_key(|r| r.key);
    rows.dedup_by_key(|r| r.key);
    fill_site_sums(&mut rows);
    Ok(rows)
}

fn fill_site_sums(rows: &mut [Fraser2JaccardRow]) {
    let (mut donors, mut acceptors) = (BTreeMap::<Site, u32>::new(), BTreeMap::<Site, u32>::new());
    for r in rows.iter() {
        let (c, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        let d_sum = donors.entry((c, d)).or_default();
        *d_sum = d_sum.saturating_add(r.split_count);
        let a_sum = acceptors.entry((c, a)).or_default();
        *a_sum = a_sum.saturating_add(r.split_count);
    }
    for r in rows.iter_mut() {
        let c = r.key.chrom_id();
        r.donor_split_sum = donors.get(&(c, r.key.donor_pos())).copied().unwrap_or(0);
        r.acceptor_split_sum = acceptors
            .get(&(c, r.key.acceptor_pos()))
            .copied()
            .unwrap_or(0);
    }
}

/// Reported cells: BH-FDR calls, or the `top_k` smallest-`p` cells per sample with `|dJ| >= 0.1`;
/// `top_k = None` (`--all`) keeps every tested cell.
fn screen(
    cohort: &[Vec<Fraser2JaccardRow>],
    n_reported: usize,
    mode: Mode,
    top_k: Option<usize>,
) -> Vec<Fraser2CohortOutlier> {
    let mut cfg = Fraser2OutlierConfig::default();
    if top_k.is_none() {
        (cfg.max_fdr, cfg.min_delta_jaccard) = (1.0, 0.0);
    } else if mode == Mode::Rank {
        cfg.max_fdr = 1.0; // keep every tested cell passing |dJ|; ranks come from p, not padj
    }
    let mut cells = recompute_cohort_beta_binomial(cohort, &cfg).1;
    cells.retain(|c| c.sample_idx < n_reported);
    cells.sort_by(|a, b| {
        a.sample_idx
            .cmp(&b.sample_idx)
            .then(a.p_value.total_cmp(&b.p_value))
            .then(a.row.key.cmp(&b.row.key))
    });
    if let (Mode::Rank, Some(top_k)) = (mode, top_k) {
        let mut seen = vec![0usize; n_reported];
        cells.retain(|c| {
            seen[c.sample_idx] += 1;
            seen[c.sample_idx] <= top_k
        });
    }
    cells
}

fn sample_summary(names: &[String], calls_per_sample: &[usize]) -> String {
    let mut out = String::from("sample\tcalls\tqc\n");
    for (name, &n) in names.iter().zip(calls_per_sample) {
        let qc = if n > QC_MAX_CALLS { "FAIL" } else { "PASS" };
        let _ = writeln!(out, "{name}\t{n}\t{qc}");
    }
    out
}

pub(crate) fn execute_splice_screen(a: &SpliceScreenArgs) -> Result<(), CliError> {
    let mode = screen_mode(a.samples.len() + a.panel.len())?;
    let mut chroms = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len() + a.panel.len());
    for (_, path) in a.samples.iter().chain(&a.panel) {
        let at = path.display();
        let text = fs::read_to_string(path)
            .map_err(|e| std::io::Error::new(e.kind(), format!("{at}: {e}")))?;
        cohort.push(parse_fraser_tsv(&text, &mut chroms).map_err(|e| match e {
            CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
            other => other,
        })?);
    }
    drop_unsplit_junctions(&mut cohort);
    let cells = screen(&cohort, a.samples.len(), mode, (!a.all).then_some(a.top_k));
    let padj = mode == Mode::Calls || a.all;
    let last = if padj { "padj_fdr" } else { "rank" };
    let mut out = format!(
        "sample\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\ttotal_denom\tjaccard\tdelta_jaccard\tp_value\t{last}\n"
    );
    let mut per_sample = vec![0usize; a.samples.len()];
    for c in &cells {
        per_sample[c.sample_idx] += 1;
        let k = c.row.key;
        let strand = match k.strand() {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let chrom = chroms
            .get(usize::from(k.chrom_id()))
            .map_or("?", String::as_str);
        let _ = write!(
            out,
            "{}\t{chrom}\t{}\t{}\t{strand}\t{}\t{}\t{:.6}\t{:.6}\t{:.6e}\t",
            a.samples[c.sample_idx].0,
            k.donor_pos(),
            k.acceptor_pos(),
            c.row.split_count,
            c.total_denom,
            c.row.jaccard,
            c.delta_jaccard,
            c.p_value
        );
        let _ = if padj {
            writeln!(out, "{:.6e}", c.padj_fdr)
        } else {
            writeln!(out, "{}", per_sample[c.sample_idx])
        };
    }
    fs::write(&a.out, out)?;
    if mode == Mode::Calls && !a.all {
        let names: Vec<String> = a.samples.iter().map(|s| s.0.clone()).collect();
        let mut path = a.out.clone().into_os_string();
        path.push(".samples.tsv");
        fs::write(path, sample_summary(&names, &per_sample))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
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
        let got = sample_summary(&names, &[50, 51]);
        assert_eq!(got, "sample\tcalls\tqc\na\t50\tPASS\nb\t51\tFAIL\n");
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
    fn splice_screen_rejects_duplicate_names_empty_cohort_and_zero_top_k() {
        let args = |v: &[&str]| -> Vec<String> { v.iter().map(|s| (*s).to_owned()).collect() };
        let bad = |v: &[&str]| parse_splice_screen_args(&args(v)).is_err();
        assert!(bad(&["-o", "o.tsv", "a=x.tsv", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "--panel", "a=y.tsv"]));
        assert!(bad(&["-o", "o.tsv", "--top-k", "0", "a=x.tsv"]));
        assert!(!bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "b=y.tsv"]));
    }
}
