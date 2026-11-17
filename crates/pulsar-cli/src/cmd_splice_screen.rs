//! `pulsar splice-screen`: cohort aberrant-splicing screen (`pulsar_core::splicing`
//! `recompute_cohort_beta_binomial`, the H14 "Rust default") over per-sample `--out-fraser` tables.
//! Gates by cohort size `N` (reported + `--panel` samples; H14 calibration, `results/v0.20_splice_screen.md`):
//! `N >= 100` BH-FDR calls, `25 <= N < 100` top-k ranks per sample (not calls), `N < 25` refused.
//! `--null bb-ae` (opt-in, #363) replaces the LOO null by the cohort beta-binomial autoencoder of
//! `pulsar_core::splicing_ae` (per-sample BY by default, `--fdr-method bh`; `--latent-q`).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::outrider_ae::MAX_Q;
use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{
    BhPadj, CohortScreen, Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig,
    PackedJunctionKey, SpliceStrand, drop_unsplit_junctions, recompute_cohort_beta_binomial,
};
use pulsar_core::splicing_ae::{SpliceAeConfig, screen_bb_ae};
use pulsar_io::partial_file::{PartialFile, write_output};

use crate::{CliError, next_arg_path, next_parsed};

/// Smallest cohort (reported + panel) that gets any output; below it the null is uncalibrated.
const MIN_RANK_N: usize = 25;
/// Smallest cohort whose BH-FDR calls are calibrated (H14: default calls inflate below 100).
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
    /// `--null bb-ae` options; `None` = the default LOO beta-binomial null.
    bb_ae: Option<SpliceAeConfig>,
}

fn sample_spec(spec: &str) -> Result<(String, PathBuf), CliError> {
    let (name, path) = spec.split_once('=').ok_or_else(|| {
        CliError::InvalidArgs(format!("expected <sample>=<fraser.tsv>, got '{spec}'"))
    })?;
    Ok((name.to_owned(), PathBuf::from(path)))
}

pub(crate) fn parse_splice_screen_args(args: &[String]) -> Result<SpliceScreenArgs, CliError> {
    let (mut samples, mut panel, mut out, mut top_k) = (Vec::new(), Vec::new(), None, 10);
    let (mut all, mut null, mut ae) = (false, String::from("loo-bb"), SpliceAeConfig::default());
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
        bb_ae: bb_ae_opts(&null, ae, fdr.as_deref())?,
    })
}

/// `--null loo-bb | bb-ae`; `--latent-q` and `--fdr-method` only apply to `bb-ae`.
fn bb_ae_opts(
    null: &str,
    mut ae: SpliceAeConfig,
    fdr: Option<&str>,
) -> Result<Option<SpliceAeConfig>, CliError> {
    let bad = |m: &str| Err(CliError::InvalidArgs(m.to_owned()));
    match null {
        "loo-bb" if ae.latent_q.is_none() && fdr.is_none() => return Ok(None),
        "loo-bb" => return bad("--latent-q and --fdr-method need --null bb-ae"),
        "bb-ae" => {}
        _ => return bad("invalid --null (expected loo-bb | bb-ae)"),
    }
    ae.fdr_method = match fdr {
        None | Some("by") => FdrMethod::By,
        Some("bh") => FdrMethod::Bh,
        Some(_) => return bad("invalid --fdr-method (expected bh | by)"),
    };
    if ae.latent_q.is_some_and(|q| q == 0 || q > MAX_Q) {
        return bad(&format!("--latent-q must be in 1..={MAX_Q}"));
    }
    Ok(Some(ae))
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

/// Reported cells: BH-FDR calls, or the `top_k` smallest-`p` cells per sample with `|dJ| >= 0.1`;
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

fn sample_summary(names: &[String], calls_per_sample: &[usize]) -> String {
    let mut out = String::from("sample\tcalls\tqc\n");
    for (name, &n) in names.iter().zip(calls_per_sample) {
        let qc = if n > QC_MAX_CALLS { "FAIL" } else { "PASS" };
        let _ = writeln!(out, "{name}\t{n}\t{qc}");
    }
    out
}

/// Row formatting context shared by the default and `--all` writers.
struct RowFmt<'a> {
    samples: &'a [(String, PathBuf)],
    chroms: &'a [String],
    padj: bool,
}

impl RowFmt<'_> {
    fn header(&self, w: &mut dyn Write) -> io::Result<()> {
        let last = if self.padj { "padj_fdr" } else { "rank" };
        writeln!(
            w,
            "sample\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\ttotal_denom\tjaccard\tdelta_jaccard\tp_value\t{last}"
        )
    }

    fn row(&self, w: &mut dyn Write, c: &Fraser2CohortOutlier, rank: usize) -> io::Result<()> {
        let k = c.row.key;
        let strand = match k.strand() {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let chrom = self
            .chroms
            .get(usize::from(k.chrom_id()))
            .map_or("?", String::as_str);
        write!(
            w,
            "{}\t{chrom}\t{}\t{}\t{strand}\t{}\t{}\t{:.6}\t{:.6}\t{:.6e}\t",
            self.samples[c.sample_idx].0,
            k.donor_pos(),
            k.acceptor_pos(),
            c.row.split_count,
            c.total_denom,
            c.row.jaccard,
            c.delta_jaccard,
            c.p_value
        )?;
        if self.padj {
            writeln!(w, "{:.6e}", c.padj_fdr)
        } else {
            writeln!(w, "{rank}")
        }
    }
}

/// The fields an `--all` row prints (48 bytes instead of the 104-byte outlier record).
struct AllCell {
    sample: u32,
    split: u32,
    denom: u32,
    key: PackedJunctionKey,
    p: f64,
    jaccard: f64,
    delta: f64,
}

impl AllCell {
    fn new(c: &Fraser2CohortOutlier) -> Self {
        Self {
            sample: u32::try_from(c.sample_idx).unwrap_or(u32::MAX),
            split: c.row.split_count,
            denom: c.total_denom,
            key: c.row.key,
            p: c.p_value,
            jaccard: c.row.jaccard,
            delta: c.delta_jaccard,
        }
    }

    /// Back to an outlier record carrying every printed field.
    fn expand(&self, padj_fdr: f64) -> Fraser2CohortOutlier {
        Fraser2CohortOutlier {
            sample_idx: self.sample as usize,
            row: Fraser2JaccardRow {
                key: self.key,
                split_count: self.split,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: 0,
                acceptor_split_sum: 0,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: self.jaccard,
            },
            total_denom: self.denom,
            cohort_mean_jaccard: 0.0,
            delta_jaccard: self.delta,
            z_score: 0.0,
            p_value: self.p,
            padj_fdr,
        }
    }
}

/// `--null bb-ae` cells to print: `padj <= max_fdr` and `|dJ| >= min` under `cfg` (every tested
/// cell with `--all`), and in rank mode the `top_k` smallest-`p` cells per sample.
#[expect(clippy::print_stderr, reason = "user-facing log of the bb-ae fit")]
fn bb_ae_cells(
    a: &SpliceScreenArgs,
    ae: &SpliceAeConfig,
    cohort: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    mode: Mode,
) -> Vec<Fraser2CohortOutlier> {
    let res = screen_bb_ae(cohort, cfg, ae, a.samples.len());
    let how = res.q_choice.as_ref().map_or_else(
        || String::from("--latent-q"),
        |c| format!("Gavish-Donoho {}, injected AUPRC {:?}", c.gd_rank, c.scores),
    );
    eprintln!(
        "pulsar splice-screen: bb-ae q = {} ({how}), {} junctions, {} rounds, {} tested cells",
        res.q,
        res.junctions,
        res.rounds,
        res.cells.len()
    );
    let mut cells = res.cells;
    cells.retain(|c| c.padj_fdr <= cfg.max_fdr && c.delta_jaccard.abs() >= cfg.min_delta_jaccard);
    if mode == Mode::Rank && !a.all {
        let mut seen = vec![0usize; a.samples.len()];
        cells.retain(|c| {
            seen[c.sample_idx] += 1;
            seen[c.sample_idx] <= a.top_k
        });
    }
    cells
}

/// `--all` without holding every cell: pass 1 keeps only each tested cell's `p` (BH needs the
/// whole family; one sweep), pass 2 rescores `batch` samples at a time and writes them in the materialised
/// (sample, `p`, junction) order with `padj` looked up from pass 1.
fn write_all(
    cohort: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    fmt: &RowFmt<'_>,
    w: &mut dyn Write,
    batch: usize,
) -> io::Result<()> {
    let screen = CohortScreen::new(cohort, cfg);
    let (tested, p_vals) = screen.cells(0..cohort.len(), cfg.max_fdr, |c| c.p_value);
    let m = tested.max(p_vals.len());
    let bh = BhPadj::new(p_vals, m);
    let n_reported = fmt.samples.len();
    for lo in (0..n_reported).step_by(batch) {
        let samples = lo..(lo + batch).min(n_reported);
        let mut cells = screen.cells(samples, cfg.max_fdr, AllCell::new).1;
        // (sample, key) is unique, so the unstable sort is deterministic
        cells.par_sort_unstable_by(|a, b| {
            a.sample
                .cmp(&b.sample)
                .then(a.p.total_cmp(&b.p))
                .then(a.key.cmp(&b.key))
        });
        for window in cells.chunks(1 << 20) {
            let bufs: Vec<io::Result<Vec<u8>>> = window
                .par_chunks(1 << 14)
                .map(|part| {
                    let mut buf = Vec::with_capacity(part.len() * 96);
                    for c in part {
                        fmt.row(&mut buf, &c.expand(bh.padj(c.p)), 0)?;
                    }
                    Ok(buf)
                })
                .collect();
            for buf in bufs {
                w.write_all(&buf?)?;
            }
        }
    }
    Ok(())
}

/// Write through a 1 MiB buffer, gzip (fast level) when `path` ends in `.gz`; via `<path>.partial`,
/// renamed when complete, so a failed run leaves no output.
fn with_output<T>(
    path: &Path,
    body: impl FnOnce(&mut dyn Write) -> io::Result<T>,
) -> io::Result<T> {
    let partial = PartialFile::for_output(path);
    let file = fs::File::create(partial.as_ref().map_or(path, PartialFile::path))?;
    let out = if path.extension().is_some_and(|e| e == "gz") {
        let mut w = BufWriter::with_capacity(1 << 20, GzEncoder::new(file, Compression::fast()));
        let out = body(&mut w)?;
        w.into_inner()
            .map_err(io::IntoInnerError::into_error)?
            .finish()?;
        out
    } else {
        let mut w = BufWriter::with_capacity(1 << 20, file);
        let out = body(&mut w)?;
        w.flush()?;
        out
    };
    partial.map_or(Ok(()), PartialFile::commit)?;
    Ok(out)
}

type Cohort = (Vec<Vec<Fraser2JaccardRow>>, Vec<String>);

fn load_cohort(a: &SpliceScreenArgs) -> Result<Cohort, CliError> {
    let mut chroms = Vec::new();
    let mut cohort = Vec::with_capacity(a.samples.len() + a.panel.len());
    for (_, path) in a.samples.iter().chain(&a.panel) {
        let at = path.display();
        let text =
            fs::read_to_string(path).map_err(|e| io::Error::new(e.kind(), format!("{at}: {e}")))?;
        cohort.push(parse_fraser_tsv(&text, &mut chroms).map_err(|e| match e {
            CliError::InvalidArgs(m) => CliError::InvalidArgs(format!("{at}: {m}")),
            other => other,
        })?);
    }
    drop_unsplit_junctions(&mut cohort);
    Ok((cohort, chroms))
}

pub(crate) fn execute_splice_screen(a: &SpliceScreenArgs) -> Result<(), CliError> {
    let mode = screen_mode(a.samples.len() + a.panel.len())?;
    let (cohort, chroms) = load_cohort(a)?;
    let cfg = screen_cfg(mode, a.all);
    let fmt = RowFmt {
        samples: &a.samples,
        chroms: &chroms,
        padj: mode == Mode::Calls || a.all,
    };
    let ae_cells = a.bb_ae.map(|ae| bb_ae_cells(a, &ae, &cohort, &cfg, mode));
    let per_sample = with_output(&a.out, |w| {
        fmt.header(w)?;
        let mut per_sample = vec![0usize; a.samples.len()];
        if a.all && ae_cells.is_none() {
            write_all(&cohort, &cfg, &fmt, w, ALL_BATCH)?;
            return Ok(per_sample);
        }
        let cells =
            ae_cells.unwrap_or_else(|| screen(&cohort, &cfg, a.samples.len(), mode, Some(a.top_k)));
        for c in &cells {
            per_sample[c.sample_idx] += 1;
            fmt.row(w, c, per_sample[c.sample_idx])?;
        }
        Ok(per_sample)
    })?;
    if mode == Mode::Calls && !a.all {
        let names: Vec<String> = a.samples.iter().map(|s| s.0.clone()).collect();
        let mut path = a.out.clone().into_os_string();
        path.push(".samples.tsv");
        write_output(Path::new(&path), sample_summary(&names, &per_sample))?;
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
        assert!(bad(&["-o", "o.tsv", "--latent-q", "3", "a=x.tsv"]));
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
}
