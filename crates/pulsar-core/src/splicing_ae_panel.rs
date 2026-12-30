//! Out-of-sample low-coverage gene-panel splicing screen (`splice-screen --gene-panel <bed>`).
//! Scores BED-overlapping junctions with `k_max >= 5` below the genome-wide `20.0/10.0` floor
//! via a LOO empirical-Bayes beta-binomial null in a separate panel Benjamini-Hochberg FDR family.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::fmath;
use crate::ln_gamma_lanes::bb_cell_lls;
use crate::outrider_ae::{MAX_Q, RIDGE, dot};
use crate::outrider_null::digamma;
use crate::size_factors::median;
use crate::splicing::{
    AMBIGUOUS_UNKNOWN, Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig,
    PackedJunctionKey, SpliceStrand, logistic,
};
use crate::splicing_ae::{MIN_Q25_DENOM, MIN_SPLIT_ONE, golden_min};
use crate::splicing_cohort::intron_jaccard_denom;
use crate::splicing_events::solve_ridge_qxq_mut;
use crate::splicing_gene::build_chrom_alias_map;
use crate::stats::{benjamini_hochberg_fdr, exact_beta_binomial_two_sided_p};

/// Minimum cohort-wide maximum split count for a low-coverage panel junction.
pub const PANEL_MIN_SPLIT_ONE: u32 = 5;

const RHO: (f64, f64) = (1e-5, 0.99);
const LN_RHO: (f64, f64) = (-11.512_925_464_970_229, -0.010_050_335_853_501_45);
const DIM: usize = MAX_Q + 1;
const LATENT_STEPS: usize = 6;

/// One 0-based half-open BED interval `[start, end)` from `--gene-panel`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PanelInterval {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub name: Option<String>,
}

/// Result of the out-of-sample gene-panel splicing screen.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PanelScreenResult {
    /// Tested panel cells of the reported samples with per-sample panel BH `padj_fdr`.
    pub cells: Vec<Fraser2CohortOutlier>,
    pub junctions: usize,
    pub tested_cells: usize,
}

/// Formatting options for `<out>.panel.tsv`.
#[derive(Debug, Clone, Copy)]
pub struct PanelTsvOpts {
    pub cfg: Fraser2OutlierConfig,
    pub calls_mode: bool,
    pub top_k: usize,
    pub all: bool,
}

fn parse_bed_line(line: &str, lineno: usize) -> Result<PanelInterval, String> {
    let f: Vec<&str> = if line.contains('\t') {
        line.split('\t').collect()
    } else {
        line.split_whitespace().collect()
    };
    if f.len() < 3 || f[0].trim().is_empty() {
        return Err(format!("line {lineno}: expected >= 3 BED columns"));
    }
    let start: u32 = f[1]
        .trim()
        .parse()
        .map_err(|_| format!("line {lineno}: bad start"))?;
    let end: u32 = f[2]
        .trim()
        .parse()
        .map_err(|_| format!("line {lineno}: bad end"))?;
    if start >= end {
        return Err(format!("line {lineno}: BED start ({start}) >= end ({end})"));
    }
    let name = f
        .get(3)
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(str::to_owned);
    Ok(PanelInterval {
        chrom: f[0].trim().to_owned(),
        start,
        end,
        name,
    })
}

/// Parse a 3+-column BED file (`chrom`, `start`, `end`, optional `name`).
///
/// Ignores blank lines, `#` comments, and `track`/`browser` header lines. Validates that each
/// interval has `start < end` and that at least one interval is present.
pub fn parse_gene_panel_bed(text: &str) -> Result<Vec<PanelInterval>, String> {
    let mut intervals = Vec::new();
    for (idx, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty()
            || line.starts_with('#')
            || matches!(line.split_whitespace().next(), Some("track" | "browser"))
        {
            continue;
        }
        intervals.push(parse_bed_line(line, idx + 1)?);
    }
    if intervals.is_empty() {
        return Err(String::from("gene panel BED contains 0 intervals"));
    }
    Ok(intervals)
}

/// Merged, sorted half-open intervals per cohort `chrom_id` for `O(log M)` overlap checks.
struct PanelIndex {
    by_chrom: Vec<Vec<(u32, u32)>>,
}

impl PanelIndex {
    fn build(intervals: &[PanelInterval], chroms: &[String]) -> Self {
        let alias = build_chrom_alias_map(chroms);
        let mut by_chrom = vec![Vec::<(u32, u32)>::new(); chroms.len().min(256)];
        for iv in intervals {
            if let Some(&cid) = alias.get(&iv.chrom)
                && let Some(slot) = by_chrom.get_mut(usize::from(cid))
            {
                slot.push((iv.start, iv.end));
            }
        }
        for ivs in &mut by_chrom {
            ivs.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
            for &(s, e) in ivs.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *ivs = merged;
        }
        Self { by_chrom }
    }

    fn overlaps(&self, key: PackedJunctionKey) -> bool {
        let (lo, hi) = (
            key.donor_pos().min(key.acceptor_pos()),
            key.donor_pos().max(key.acceptor_pos()),
        );
        self.by_chrom
            .get(usize::from(key.chrom_id()))
            .and_then(|ivs| ivs.get(ivs.partition_point(|&(_, end)| end <= lo)))
            .is_some_and(|&(s, _)| if lo == hi { s <= lo } else { s < hi })
    }
}

#[inline]
const fn pack_site(chrom_id: u8, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

struct SamplePanelSlice {
    rows: Vec<(PackedJunctionKey, Fraser2JaccardRow)>,
    donors: FxHashMap<u64, (u32, u32)>,
    acceptors: FxHashMap<u64, (u32, u32)>,
}

fn passes_genome_wide_filter(k: &[f64], n: &[f64]) -> bool {
    let mut s = n.to_vec();
    s.sort_by(f64::total_cmp);
    k.iter().any(|&v| v >= MIN_SPLIT_ONE)
        && s.get(s.len().saturating_sub(1) >> 2)
            .is_some_and(|&v| v >= MIN_Q25_DENOM)
}

fn zero_split_row(
    key: PackedJunctionKey,
    (d_sum, u_d): (u32, u32),
    (a_sum, u_a): (u32, u32),
    pseudo: f64,
) -> (Fraser2JaccardRow, u32) {
    let d = d_sum
        .saturating_add(a_sum)
        .saturating_add(u_d)
        .saturating_add(u_a);
    let jaccard = if d > 0 {
        pseudo / (f64::from(d) + 2.0 * pseudo)
    } else {
        0.0
    };
    (
        Fraser2JaccardRow {
            key,
            split_count: 0,
            ambiguous_split: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: d_sum,
            acceptor_split_sum: a_sum,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        },
        d,
    )
}

/// Pass 1: collect all panel-overlapping junctions with cohort-wide `max_split >= 5`.
fn find_panel_candidate_keys(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    panel_idx: &PanelIndex,
) -> Vec<PackedJunctionKey> {
    let hits: Vec<Vec<(PackedJunctionKey, u32)>> = cohort_rows
        .par_iter()
        .map(|rows| {
            rows.iter()
                .filter(|r| r.split_count > 0 && panel_idx.overlaps(r.key))
                .map(|r| (r.key, r.split_count))
                .collect()
        })
        .collect();
    let mut max_sp = BTreeMap::<PackedJunctionKey, u32>::new();
    for (key, sp) in hits.into_iter().flatten() {
        max_sp
            .entry(key)
            .and_modify(|e| *e = (*e).max(sp))
            .or_insert(sp);
    }
    max_sp
        .into_iter()
        .filter_map(|(k, m)| (m >= PANEL_MIN_SPLIT_ONE).then_some(k))
        .collect()
}

/// Pass 2: gather only candidate junction rows and their splice-site coverages per sample.
fn gather_sample_slices(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    keys: &[PackedJunctionKey],
) -> Vec<SamplePanelSlice> {
    let key_set: FxHashSet<_> = keys.iter().copied().collect();
    let (mut d_sites, mut a_sites) = (FxHashSet::default(), FxHashSet::default());
    for k in keys {
        d_sites.insert(pack_site(k.chrom_id(), k.donor_pos()));
        a_sites.insert(pack_site(k.chrom_id(), k.acceptor_pos()));
    }
    cohort_rows
        .par_iter()
        .map(|rows| {
            let (mut matched, mut donors, mut acceptors) =
                (Vec::new(), FxHashMap::default(), FxHashMap::default());
            for &r in rows {
                if key_set.contains(&r.key) {
                    matched.push((r.key, r));
                }
                let ds = pack_site(r.key.chrom_id(), r.key.donor_pos());
                if d_sites.contains(&ds) {
                    donors
                        .entry(ds)
                        .or_insert((r.donor_split_sum, r.unsplit_donor));
                }
                let as_ = pack_site(r.key.chrom_id(), r.key.acceptor_pos());
                if a_sites.contains(&as_) {
                    acceptors
                        .entry(as_)
                        .or_insert((r.acceptor_split_sum, r.unsplit_acceptor));
                }
            }
            matched.sort_unstable_by_key(|&(k, _)| k);
            matched.dedup_by_key(|(k, _)| *k);
            SamplePanelSlice {
                rows: matched,
                donors,
                acceptors,
            }
        })
        .collect()
}

fn fit_rho_eb(cells: &[(f64, f64, f64)], prior_rho: f64) -> f64 {
    let ln_prior = fmath::ln(prior_rho);
    fmath::exp(golden_min(LN_RHO.0, LN_RHO.1, |lr| {
        let rho = fmath::exp(lr);
        let mut sum = -0.0;
        bb_cell_lls(cells, (1.0 - rho) / rho, |ll| sum += ll);
        0.5 * (lr - ln_prior).powi(2) - sum
    }))
}

/// Intercept-only LOO empirical-Bayes beta-binomial null (`q = 0`).
fn eval_loo_intercept(
    obs: &[(usize, Fraser2JaccardRow, u32)],
    target_pos: usize,
    prior_rho: f64,
) -> (f64, f64) {
    let bg_ns: Vec<f64> = (obs.iter().enumerate())
        .filter(|&(i, _)| i != target_pos)
        .map(|(_, &(_, _, d))| f64::from(d))
        .collect();
    let cap = (1.5 * median(&bg_ns)).max(MIN_Q25_DENOM);
    let (mut sum_k, mut sum_n) = (0.5_f64, 1.0_f64);
    for (i, &(_, row, d)) in obs.iter().enumerate() {
        if i != target_pos {
            let (k_f, n_f) = (f64::from(row.split_count.min(d)), f64::from(d));
            let scale = if n_f > cap { cap / n_f } else { 1.0 };
            (sum_k, sum_n) = (sum_k + k_f * scale, sum_n + n_f * scale);
        }
    }
    let mu = (sum_k / sum_n).clamp(1e-5, 1.0 - 1e-5);
    let cells: Vec<(f64, f64, f64)> = (obs.iter().enumerate())
        .filter(|&(i, _)| i != target_pos)
        .map(|(_, &(_, row, d))| (f64::from(row.split_count.min(d)), f64::from(d), mu))
        .collect();
    let rho_base = fit_rho_eb(&cells, prior_rho);
    let eff_n: f64 = cells
        .iter()
        .map(|&(_, n, _)| n / (1.0 + (n - 1.0) * rho_base))
        .sum::<f64>()
        + 1.0;
    (mu, (rho_base + mu * (1.0 - mu) / eff_n).clamp(RHO.0, RHO.1))
}

fn add_design_outer(info: &mut [[f64; DIM]; DIM], h: &[f64], weight: f64) {
    let dim = h.len();
    for (row_idx, row) in info.iter_mut().enumerate().take(dim + 1) {
        let wr = weight * h.get(row_idx).copied().unwrap_or(1.0);
        for (dst, &val) in row.iter_mut().zip(h) {
            *dst += wr * val;
        }
        row[dim] += wr;
    }
}

fn latent_step_info(
    obs: &[(usize, Fraser2JaccardRow, u32)],
    target_pos: usize,
    latent: &[Vec<f64>],
    beta: &[f64; DIM],
    theta: f64,
) -> ([[f64; DIM]; DIM], [f64; DIM]) {
    let dim = latent.first().map_or(0, Vec::len).min(MAX_Q);
    let (mut info, mut score) = ([[0.0_f64; DIM]; DIM], [0.0_f64; DIM]);
    for (i, &(sample, row, denom)) in obs.iter().enumerate() {
        if i == target_pos {
            continue;
        }
        let (k_f, n_f, hs) = (
            f64::from(row.split_count.min(denom)),
            f64::from(denom),
            &latent[sample][..dim],
        );
        let mu = logistic(dot(hs, &beta[..dim]) + beta[dim]).clamp(1e-5, 1.0 - 1e-5);
        let (alpha, beta_p, var) = (mu * theta, (1.0 - mu) * theta, mu * (1.0 - mu));
        add_design_outer(&mut info, hs, n_f * var * (1.0 + theta) / (n_f + theta));
        let resid = theta
            * var
            * (digamma(k_f + alpha) - digamma(alpha) - digamma(n_f - k_f + beta_p)
                + digamma(beta_p));
        for (dst, &val) in score.iter_mut().zip(hs) {
            *dst += resid * val;
        }
        score[dim] += resid;
    }
    for idx in 0..dim {
        (info[idx][idx], score[idx]) = (info[idx][idx] + RIDGE, score[idx] - RIDGE * beta[idx]);
    }
    let mu_b = logistic(beta[dim]);
    (info[dim][dim], score[dim]) = (
        info[dim][dim] + mu_b * (1.0 - mu_b),
        score[dim] + 0.5 - mu_b,
    );
    (info, score)
}

/// Out-of-sample LOO penalized beta-binomial regression against frozen `bb-ae` latent factors.
fn eval_loo_with_latent(
    obs: &[(usize, Fraser2JaccardRow, u32)],
    target_pos: usize,
    latent: &[Vec<f64>],
    prior_rho: f64,
) -> (f64, f64) {
    let dim = latent.first().map_or(0, Vec::len).min(MAX_Q);
    let (mu0, rho0) = eval_loo_intercept(obs, target_pos, prior_rho);
    let mut beta = [0.0_f64; DIM];
    beta[dim] = fmath::ln(mu0 / (1.0 - mu0));
    let theta0 = (1.0 - rho0) / rho0;
    for _ in 0..LATENT_STEPS {
        let (mut info, mut score) = latent_step_info(obs, target_pos, latent, &beta, theta0);
        let step = solve_ridge_qxq_mut(&mut info, &mut score, dim + 1);
        let mut moved = 0.0_f64;
        for (dst, &st) in beta.iter_mut().zip(&step).take(dim + 1) {
            let delta = st.clamp(-2.0, 2.0);
            *dst += delta;
            moved = moved.max(delta.abs());
        }
        if moved < 0.02 {
            break;
        }
    }
    let pred_mu = |s: usize| {
        logistic(dot(&latent[s][..dim], &beta[..dim]) + beta[dim]).clamp(1e-5, 1.0 - 1e-5)
    };
    let s_target = obs[target_pos].0;
    let mu = pred_mu(s_target);
    let cells: Vec<(f64, f64, f64)> = (obs.iter().enumerate())
        .filter(|&(i, _)| i != target_pos)
        .map(|(_, &(s, row, d))| (f64::from(row.split_count.min(d)), f64::from(d), pred_mu(s)))
        .collect();
    let rho_base = fit_rho_eb(&cells, prior_rho);
    let (mut info, _) =
        latent_step_info(obs, target_pos, latent, &beta, (1.0 - rho_base) / rho_base);
    let mut design = [0.0_f64; DIM];
    design[..dim].copy_from_slice(&latent[s_target][..dim]);
    design[dim] = 1.0;
    let mut rhs = design;
    let var = dot(
        &design[..=dim],
        &solve_ridge_qxq_mut(&mut info, &mut rhs, dim + 1)[..=dim],
    )
    .max(0.0);
    (mu, (rho_base + mu * (1.0 - mu) * var).clamp(RHO.0, RHO.1))
}

fn collect_panel_obs(
    key: PackedJunctionKey,
    slices: &[SamplePanelSlice],
    pseudocount: f64,
) -> Option<Vec<(usize, Fraser2JaccardRow, u32)>> {
    let (n_samples, mut obs) = (slices.len(), Vec::with_capacity(slices.len()));
    let (mut k_vec, mut n_vec) = (vec![0.0_f64; n_samples], vec![0.0_f64; n_samples]);
    let d_site = pack_site(key.chrom_id(), key.donor_pos());
    let a_site = pack_site(key.chrom_id(), key.acceptor_pos());
    for (s, sl) in slices.iter().enumerate() {
        let (row, denom) = sl.rows.binary_search_by_key(&key, |&(k, _)| k).map_or_else(
            |_| {
                zero_split_row(
                    key,
                    sl.donors.get(&d_site).copied().unwrap_or((0, 0)),
                    sl.acceptors.get(&a_site).copied().unwrap_or((0, 0)),
                    pseudocount,
                )
            },
            |idx| {
                let r = sl.rows[idx].1;
                (r, intron_jaccard_denom(&r))
            },
        );
        (k_vec[s], n_vec[s]) = (f64::from(row.split_count.min(denom)), f64::from(denom));
        if denom > 0 {
            obs.push((s, row, denom));
        }
    }
    (!passes_genome_wide_filter(&k_vec, &n_vec) && obs.len() >= 3).then_some(obs)
}

fn score_panel_junction(
    key: PackedJunctionKey,
    slices: &[SamplePanelSlice],
    cfg: &Fraser2OutlierConfig,
    n_reported: usize,
    latent: Option<&[Vec<f64>]>,
) -> Option<Vec<Fraser2CohortOutlier>> {
    let obs = collect_panel_obs(key, slices, cfg.pseudocount)?;
    let (min_cov, prior_rho) = (
        cfg.min_coverage.max(1),
        cfg.rho_dispersion.clamp(RHO.0, RHO.1),
    );
    let use_latent =
        latent.filter(|h| h.len() == slices.len() && h.first().is_some_and(|v| !v.is_empty()));
    let mut out = Vec::new();
    for (pos, &(sample_idx, row, total_denom)) in obs.iter().enumerate() {
        if sample_idx >= n_reported || total_denom < min_cov {
            continue;
        }
        let (mu, rho) = match use_latent {
            Some(h) => eval_loo_with_latent(&obs, pos, h, prior_rho),
            None => eval_loo_intercept(&obs, pos, prior_rho),
        };
        let (k, d) = (row.split_count.min(total_denom), f64::from(total_denom));
        let p_value = exact_beta_binomial_two_sided_p(k, total_denom, mu, rho);
        let delta = f64::from(k) / d - mu;
        let sd = (mu * (1.0 - mu) * (1.0 + (d - 1.0) * rho) / d).sqrt();
        out.push(Fraser2CohortOutlier {
            sample_idx,
            row,
            total_denom,
            cohort_mean_jaccard: mu,
            delta_jaccard: delta,
            z_score: delta / sd.max(1e-9),
            p_value,
            padj_fdr: 1.0,
        });
    }
    Some(out)
}

/// Score low-coverage (`k_max >= 5`, below genome-wide `20.0/10.0`) panel junctions out-of-sample
/// with per-sample Benjamini-Hochberg FDR in a separate panel family.
///
/// The fifth argument pairs `(n_reported, optional_frozen_latent_factors)`.
#[must_use]
pub fn screen_gene_panel(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    chroms: &[String],
    intervals: &[PanelInterval],
    cfg: &Fraser2OutlierConfig,
    (n_reported, latent): (usize, Option<&[Vec<f64>]>),
) -> PanelScreenResult {
    let n_reported = n_reported.min(cohort_rows.len());
    if cohort_rows.len() < 3 || n_reported == 0 || intervals.is_empty() {
        return PanelScreenResult::default();
    }
    let keys = find_panel_candidate_keys(cohort_rows, &PanelIndex::build(intervals, chroms));
    if keys.is_empty() {
        return PanelScreenResult::default();
    }
    let slices = gather_sample_slices(cohort_rows, &keys);
    let scored: Vec<_> = keys
        .par_iter()
        .map(|&key| score_panel_junction(key, &slices, cfg, n_reported, latent))
        .collect();
    let (mut junctions, mut cells) = (0usize, Vec::new());
    for item in scored.into_iter().flatten() {
        junctions += 1;
        cells.extend(item);
    }
    let tested_cells = cells.len();
    cells.par_sort_unstable_by(|a, b| {
        a.sample_idx
            .cmp(&b.sample_idx)
            .then(a.p_value.total_cmp(&b.p_value))
            .then(a.row.key.cmp(&b.row.key))
    });
    for block in cells.chunk_by_mut(|a, b| a.sample_idx == b.sample_idx) {
        let p_vals: Vec<f64> = block.iter().map(|c| c.p_value).collect();
        for (c, q) in block.iter_mut().zip(benjamini_hochberg_fdr(&p_vals)) {
            c.padj_fdr = q;
        }
    }
    PanelScreenResult {
        cells,
        junctions,
        tested_cells,
    }
}

fn write_panel_row(
    out: &mut String,
    c: &Fraser2CohortOutlier,
    (names, chroms): (&[String], &[String]),
    show_padj: bool,
    rank: usize,
) {
    let k = c.row.key;
    let st = match k.strand() {
        SpliceStrand::Forward => '+',
        SpliceStrand::Reverse => '-',
        _ => '.',
    };
    let chr = chroms
        .get(usize::from(k.chrom_id()))
        .map_or("?", String::as_str);
    let sn = names.get(c.sample_idx).map_or("?", String::as_str);
    let _ = write!(
        out,
        "{sn}\t{chr}\t{}\t{}\t{st}\t{}\t{}\t{:.6}\t{:.6}\t{:.6e}\t",
        k.donor_pos(),
        k.acceptor_pos(),
        c.row.split_count,
        c.total_denom,
        c.row.jaccard,
        c.delta_jaccard,
        c.p_value
    );
    let _ = if show_padj {
        write!(out, "{:.6e}\t", c.padj_fdr)
    } else {
        write!(out, "{rank}\t")
    };
    let _ = match c.row.ambiguous_split {
        AMBIGUOUS_UNKNOWN => writeln!(out, "NA"),
        n => writeln!(out, "{n}"),
    };
}

/// Format `<out>.panel.tsv` using the standard 12-column `splice-screen` schema.
#[must_use]
pub fn format_panel_tsv(
    result: &PanelScreenResult,
    sample_names: &[String],
    chroms: &[String],
    opts: PanelTsvOpts,
) -> String {
    let show_padj = opts.calls_mode || opts.all;
    let last = if show_padj { "padj_fdr" } else { "rank" };
    let mut out = format!(
        "sample\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\ttotal_denom\tjaccard\t\
         delta_jaccard\tp_value\t{last}\tn_split_ambiguous\n"
    );
    let mut per_sample = vec![0usize; sample_names.len()];
    for c in &result.cells {
        let cnt = per_sample.get(c.sample_idx).copied().unwrap_or(usize::MAX);
        let skip = !opts.all
            && (c.delta_jaccard.abs() < opts.cfg.min_delta_jaccard
                || (opts.calls_mode && c.padj_fdr > opts.cfg.max_fdr)
                || (!opts.calls_mode && cnt >= opts.top_k));
        if skip {
            continue;
        }
        if let Some(slot) = per_sample.get_mut(c.sample_idx) {
            *slot += 1;
        }
        write_panel_row(&mut out, c, (sample_names, chroms), show_padj, cnt + 1);
    }
    out
}

#[cfg(test)]
mod tests {
    use rayon::ThreadPoolBuilder as Pool;

    use super::*;
    use crate::splicing_ae_screen::{SpliceAeConfig, screen_bb_ae};

    fn mk(don: u32, acc: u32, sp: u32, u: u32) -> Fraser2JaccardRow {
        let key = PackedJunctionKey::new(0, don, acc, SpliceStrand::Forward).expect("key");
        let jaccard = f64::from(sp) / f64::from((sp + u).max(1));
        Fraser2JaccardRow {
            key,
            split_count: sp,
            ambiguous_split: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: sp,
            acceptor_split_sum: sp,
            unsplit_donor: u,
            unsplit_acceptor: 0,
            jaccard,
        }
    }

    #[test]
    fn bed_parser_handles_headers_comments_and_rejects_invalid() {
        let bed = "# c\ntrack p\nbrowser x\n\nchr1\t1000\t2000\tG1\nchr2 3000 4000\n";
        let ivs = parse_gene_panel_bed(bed).expect("bed");
        assert_eq!(
            (ivs.len(), ivs[0].start, ivs[0].end, ivs[0].name.as_deref()),
            (2, 1000, 2000, Some("G1"))
        );
        assert_eq!(ivs[1].name, None);
        for bad in ["#\n", "c\t2\t2\n", "c\t3\t2\n", "c\t1\n", "c\tx\t2\n"] {
            assert!(parse_gene_panel_bed(bad).is_err());
        }
    }

    #[test]
    fn panel_detects_low_cov_outlier_missed_by_genome_wide_bb_ae_and_is_deterministic() {
        let chroms = vec![String::from("chr1")];
        let cohort: Vec<Vec<_>> = (0..30usize)
            .map(|s| {
                let (sp, u) = if s == 0 { (12, 8) } else { (0, 18) };
                vec![
                    mk(1200, 1500, 60, 20),
                    mk(2000, 2500, sp, u),
                    mk(9000, 9500, sp, u),
                ]
            })
            .collect();
        let cfg = Fraser2OutlierConfig::default();
        let ae = SpliceAeConfig {
            latent_q: Some(1),
            ..Default::default()
        };
        let gw = screen_bb_ae(&cohort, &cfg, &ae, 5);
        assert!(gw.junctions == 1 && gw.cells.iter().all(|c| c.row.key.donor_pos() == 1200));
        let ivs = parse_gene_panel_bed("1\t1000\t5000\tG1\n").expect("bed");
        let run = |th, lat| {
            Pool::new()
                .num_threads(th)
                .build()
                .expect("p")
                .install(|| screen_gene_panel(&cohort, &chroms, &ivs, &cfg, (5, lat)))
        };
        let (r1, r16) = (run(1, None), run(16, None));
        assert!(r1 == r16 && r1.junctions == 1);
        let lat: Vec<Vec<f64>> = (0..30)
            .map(|s| vec![if s % 2 == 0 { 0.5 } else { -0.5 }])
            .collect();
        for res in [r1, run(4, Some(&lat))] {
            assert!(
                res.cells.iter().any(|c| c.sample_idx == 0
                    && c.row.key.donor_pos() == 2000
                    && c.padj_fdr < 0.01)
            );
        }
    }
}
