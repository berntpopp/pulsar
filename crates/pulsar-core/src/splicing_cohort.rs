//! `FRASER 2.0`-style Intron-Jaccard leave-one-out (`LOO`) Beta-Binomial cohort outlier screen
//! (one implementation for `pulsar-core` and `pulsar-eval`, `#339`): CSR cohort gather, logit-SVD
//! latent confounder basis (`q <= 4`), per-junction overdispersion `rho` (grid MLE, most extreme
//! sample dropped, log-normal prior at `rho_dispersion`), exact two-sided Beta-Binomial `p`, BH FDR.

use rayon::prelude::*;

use crate::fmath;
use crate::ln_gamma_lanes::add_bb_lls;
use crate::size_factors::median;
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, logistic,
    logit_clamped, power_iter_svd_vec, solve_ridge_qxq,
};
use crate::stats::exact_beta_binomial_two_sided_p;

#[inline]
const fn pack_splice_site(chrom_id: u8, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

#[derive(Debug)]
pub(crate) struct CsrTable<K, V> {
    pub(crate) keys: Vec<K>,
    offsets: Vec<usize>,
    postings: Vec<V>,
}

impl<K: Ord, V> CsrTable<K, V> {
    #[inline]
    fn slice_at(&self, idx: usize) -> &[V] {
        &self.postings[self.offsets[idx]..self.offsets[idx + 1]]
    }

    #[inline]
    fn slice_for_key(&self, key: &K) -> &[V] {
        self.keys
            .binary_search(key)
            .map_or(&[], |idx| self.slice_at(idx))
    }
}

#[derive(Debug)]
pub(crate) struct CohortSpliceCsr {
    pub(crate) junctions: CsrTable<PackedJunctionKey, (u32, u32)>,
    donors: CsrTable<u64, (u32, u32, u32)>,
    acceptors: CsrTable<u64, (u32, u32, u32)>,
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "sample and row indices fit in u32"
)]
fn build_table_csr<K, V, F>(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    extract: F,
    sidx: fn(&V) -> u32,
) -> CsrTable<K, V>
where
    K: Copy + Ord + Send + Sync,
    V: Copy + Ord + Send + Sync,
    F: Fn(u32, u32, &Fraser2JaccardRow) -> (K, u32, V) + Sync,
{
    let mut pairs: Vec<(K, V)> = cohort_rows
        .par_iter()
        .enumerate()
        .flat_map(|(s_idx, rows)| {
            let mut v: Vec<(K, u32, V)> = (rows.iter().enumerate())
                .map(|(r_idx, r)| extract(s_idx as u32, r_idx as u32, r))
                .collect();
            v.sort_unstable();
            v.dedup_by_key(|(k, _, _)| *k);
            v.into_iter()
                .map(|(k, _, val)| (k, val))
                .collect::<Vec<_>>()
        })
        .collect();
    pairs.par_sort_unstable_by_key(|&(k, ref v)| (k, sidx(v)));
    let (mut keys, mut offsets, mut postings) =
        (Vec::new(), Vec::new(), Vec::with_capacity(pairs.len()));
    for (idx, (k, v)) in pairs.into_iter().enumerate() {
        if keys.last().copied() != Some(k) {
            keys.push(k);
            offsets.push(idx);
        }
        postings.push(v);
    }
    offsets.push(postings.len());
    CsrTable {
        keys,
        offsets,
        postings,
    }
}

// shortcut: zero-split reconstruction uses only splice-site coverage from observed junctions in that sample
pub(crate) fn build_cohort_csr(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> CohortSpliceCsr {
    let site = |acc: bool| {
        build_table_csr(
            cohort_rows,
            move |s, _, r| {
                let (p, sum, u) = if acc {
                    (
                        r.key.acceptor_pos(),
                        r.acceptor_split_sum,
                        r.unsplit_acceptor,
                    )
                } else {
                    (r.key.donor_pos(), r.donor_split_sum, r.unsplit_donor)
                };
                (pack_splice_site(r.key.chrom_id(), p), 0, (s, sum, u))
            },
            |v| v.0,
        )
    };
    let juncs = build_table_csr(
        cohort_rows,
        |s, i, r| (r.key, r.split_count, (s, i)),
        |v| v.0,
    );
    CohortSpliceCsr {
        junctions: juncs,
        donors: site(false),
        acceptors: site(true),
    }
}

#[inline]
fn pop_site_posting(slice: &mut &[(u32, u32, u32)], target: u32) -> (u32, u32) {
    if let Some(&(s, sum, unsplit)) = slice.first()
        && s == target
    {
        *slice = &slice[1..];
        (sum, unsplit)
    } else {
        (0, 0)
    }
}

/// Deduplicated Intron-Jaccard denominator `k + (d_sum - k) + (a_sum - k) + u_d + u_a` (`#292`).
#[inline]
#[must_use]
pub const fn intron_jaccard_denom(r: &Fraser2JaccardRow) -> u32 {
    r.split_count
        .saturating_add(r.donor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.acceptor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.unsplit_donor)
        .saturating_add(r.unsplit_acceptor)
}

#[inline]
fn zero_split_row(
    key: PackedJunctionKey,
    (donor_split_sum, unsplit_donor): (u32, u32),
    (acceptor_split_sum, unsplit_acceptor): (u32, u32),
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let denom = donor_split_sum + acceptor_split_sum + unsplit_donor + unsplit_acceptor;
    let jaccard = if denom > 0 {
        pseudocount / (f64::from(denom) + 2.0 * pseudocount)
    } else {
        0.0
    };
    let row = Fraser2JaccardRow {
        key,
        split_count: 0,
        ambiguous_split: 0,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum,
        acceptor_split_sum,
        unsplit_donor,
        unsplit_acceptor,
        jaccard,
    };
    (row, denom)
}

pub(crate) fn collect_active_samples_for_junction(
    (cohort_rows, csr): (&[Vec<Fraser2JaccardRow>], &CohortSpliceCsr),
    k_idx: usize,
    cfg: &Fraser2OutlierConfig,
    (s_lo, s_hi): (usize, usize),
    obs: &mut Vec<(usize, Fraser2JaccardRow, u32)>,
) -> f64 {
    obs.clear();
    let (lo, hi) = (
        u32::try_from(s_lo).unwrap_or(u32::MAX),
        u32::try_from(s_hi).unwrap_or(u32::MAX),
    );
    let key = csr.junctions.keys[k_idx];
    let (d_k, a_k) = (
        pack_splice_site(key.chrom_id(), key.donor_pos()),
        pack_splice_site(key.chrom_id(), key.acceptor_pos()),
    );
    let (mut j_s, mut d_s, mut a_s) = (
        csr.junctions.slice_at(k_idx),
        csr.donors.slice_for_key(&d_k),
        csr.acceptors.slice_for_key(&a_k),
    );
    if lo > 0 {
        j_s = &j_s[j_s.partition_point(|p| p.0 < lo)..];
        d_s = &d_s[d_s.partition_point(|p| p.0 < lo)..];
        a_s = &a_s[a_s.partition_point(|p| p.0 < lo)..];
    }
    let mut j_sum = 0.0_f64;
    while !j_s.is_empty() || !d_s.is_empty() || !a_s.is_empty() {
        let s_j = j_s.first().map_or(u32::MAX, |p| p.0);
        let s_u32 = s_j
            .min(d_s.first().map_or(u32::MAX, |p| p.0))
            .min(a_s.first().map_or(u32::MAX, |p| p.0));
        if s_u32 >= hi {
            break;
        }
        let d_pair = pop_site_posting(&mut d_s, s_u32);
        let a_pair = pop_site_posting(&mut a_s, s_u32);
        let (row, denom) = if s_j == s_u32 {
            let (s_idx, r_idx) = j_s[0];
            j_s = &j_s[1..];
            let r = cohort_rows[s_idx as usize][r_idx as usize];
            (r, intron_jaccard_denom(&r))
        } else {
            zero_split_row(key, d_pair, a_pair, cfg.pseudocount)
        };
        if denom >= cfg.min_coverage {
            j_sum += row.jaccard;
            obs.push((s_u32 as usize, row, denom));
        }
    }
    j_sum
}

/// Smallest `rho` of the grid and of the prior.
const MIN_RHO: f64 = 1e-5;

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn estimate_mle_rho(obs: &[(usize, Fraser2JaccardRow, u32)], j_sum: f64, prior_rho: f64) -> f64 {
    const RHO_GRID: [f64; 12] = [
        MIN_RHO, 5e-5, 2e-4, 1e-3, 3e-3, 1e-2, 2.5e-2, 5e-2, 0.10, 0.20, 0.40, 0.70,
    ];
    if obs.len() < 4 {
        return prior_rho;
    }
    let med_l = logit_clamped(median(&obs.iter().map(|o| o.1.jaccard).collect::<Vec<_>>()));
    let mut top = [(0usize, -1.0_f64); 2];
    for (i, &(_, row, _)) in obs.iter().enumerate() {
        let d = (logit_clamped(row.jaccard) - med_l).abs();
        if d > top[0].1 {
            top = [(i, d), top[0]];
        } else if d > top[1].1 {
            top[1] = (i, d);
        }
    }
    let ((i1, _), (i2, d2)) = (top[0], top[1]);
    let drop2 = (obs.len() >= 8 && d2 >= 2.5).then_some(i2);
    let dropped_j = obs[i1].1.jaccard + drop2.map_or(0.0, |i| obs[i].1.jaccard);
    let kept = (obs.len() - 1 - usize::from(drop2.is_some())) as f64;
    let mu_bg = ((j_sum - dropped_j) / kept).clamp(1e-5, 1.0 - 1e-5);
    let cells: Vec<(f64, f64)> = (obs.iter().enumerate())
        .filter(|&(i, _)| i != i1 && drop2 != Some(i))
        .map(|(_, &(_, row, d))| (f64::from(row.split_count.min(d)), f64::from(d)))
        .collect();
    let (mut best_rho, mut best_ll) = (prior_rho, f64::NEG_INFINITY);
    for &rho in &RHO_GRID {
        let theta = (1.0 - rho) / rho;
        let prior = -0.5 * ((fmath::ln(rho) - fmath::ln(prior_rho)).powi(2));
        let ll = add_bb_lls(prior, &cells, (mu_bg * theta, (1.0 - mu_bg) * theta), theta);
        if ll > best_ll {
            (best_rho, best_ll) = (rho, ll);
        }
    }
    best_rho
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn fill_centered_logit_row(obs: &[(usize, Fraser2JaccardRow, u32)], row: &mut [f64]) -> bool {
    if obs.len() < 6 {
        return false;
    }
    let logits: Vec<f64> = obs
        .iter()
        .map(|&(_, r, _)| logit_clamped(r.jaccard))
        .collect();
    let (lo, hi) = logits
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    if hi - lo < 0.20 {
        return false;
    }
    let med = median(&logits);
    row.fill(0.0);
    for (&(s_idx, _, _), &lg) in obs.iter().zip(&logits) {
        row[s_idx] = (lg - med).clamp(-2.5, 2.5);
    }
    let mean = row.iter().sum::<f64>() / (row.len() as f64);
    for v in row.iter_mut() {
        *v -= mean;
    }
    true
}

#[expect(clippy::cast_precision_loss, reason = "matrix dimensions fit in f64")]
fn extract_csr_confounder_basis(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Vec<f64>> {
    let n_samples = cohort_rows.len();
    let n_keys = csr.junctions.keys.len();
    if n_samples < 6 || n_keys < 6 {
        return Vec::new();
    }
    let eligible: Vec<usize> = (0..n_keys)
        .filter(|&k| csr.junctions.offsets[k + 1] - csr.junctions.offsets[k] >= 6)
        .collect();
    if eligible.len() < 6 {
        return Vec::new();
    }
    let step = eligible.len().div_ceil(2_048).max(1);
    let (mut gram, mut row, mut obs, mut j_used) = (
        vec![0.0_f64; n_samples * n_samples],
        vec![0.0_f64; n_samples],
        Vec::with_capacity(n_samples),
        0usize,
    );
    for &k_idx in eligible.iter().step_by(step) {
        let at = (cohort_rows, csr);
        collect_active_samples_for_junction(at, k_idx, cfg, (0, usize::MAX), &mut obs);
        if !fill_centered_logit_row(&obs, &mut row) {
            continue;
        }
        j_used += 1;
        for (r, &yr) in row.iter().enumerate() {
            for (dst, &yc) in gram[r * n_samples..(r + 1) * n_samples]
                .iter_mut()
                .zip(&row)
            {
                *dst += yr * yc;
            }
        }
    }
    let trace: f64 = (0..n_samples).map(|i| gram[i * n_samples + i]).sum();
    if j_used < 6 || trace <= 1e-9 {
        return Vec::new();
    }
    let (n_f, j_f) = (n_samples as f64, j_used as f64);
    let mp_edge = (trace / n_f) * (1.0 + (n_f / j_f).sqrt()).powi(2);
    let mut basis = Vec::new();
    for _ in 0..(n_samples >> 2).clamp(1, 4) {
        let (lambda, vec) = power_iter_svd_vec(&mut gram, n_samples, &basis);
        let max_w2 = vec.iter().map(|&x| x * x).fold(0.0_f64, f64::max);
        if lambda > 1.15 * mp_edge && (lambda / trace) >= 0.15 && max_w2 <= 0.45 {
            basis.push(vec);
        } else {
            break;
        }
    }
    basis
}

struct JunctionSvdStats(
    f64,
    f64,
    Vec<f64>,
    [f64; 4],
    [f64; 4],
    [[f64; 4]; 4],
    Vec<f64>,
);

impl JunctionSvdStats {
    fn build(obs: &[(usize, Fraser2JaccardRow, u32)], basis: &[Vec<f64>]) -> Self {
        let logits: Vec<f64> = obs
            .iter()
            .map(|&(_, r, _)| logit_clamped(r.jaccard))
            .collect();
        let med = median(&logits);
        let y_win: Vec<f64> = logits.iter().map(|&x| (x - med).clamp(-2.5, 2.5)).collect();
        let (sum_y, q) = (y_win.iter().sum(), basis.len().min(4));
        let (mut sv, mut svy, mut svv) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        for (&(s, _, _), &y) in obs.iter().zip(&y_win) {
            for i in 0..q {
                let vi = basis[i][s];
                (sv[i], svy[i]) = (sv[i] + vi, svy[i] + vi * y);
                for j in 0..q {
                    svv[i][j] += vi * basis[j][s];
                }
            }
        }
        Self(med, sum_y, y_win, sv, svy, svv, logits)
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn loo_base_int(&self, target_pos: usize) -> f64 {
        let bg_n = (self.2.len() - 1) as f64;
        if self.6.len() > 64 || self.6.len() <= 2 {
            return self.0 + (self.1 - self.2[target_pos]) / bg_n;
        }
        let bg: Vec<f64> = (self.6.iter().enumerate())
            .filter_map(|(i, &v)| (i != target_pos).then_some(v))
            .collect();
        let med = median(&bg);
        let sum_y: f64 = bg.iter().map(|&x| (x - med).clamp(-2.5, 2.5)).sum();
        med + sum_y / bg_n
    }

    fn fit_slopes(
        &self,
        bg_n: f64,
        y_mean: f64,
        drop: Option<(usize, f64)>,
        basis: &[Vec<f64>],
    ) -> ([f64; 4], [f64; 4]) {
        let q = basis.len().min(4);
        let (mut v_means, mut rhs, mut mat) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        let y_p = drop.map_or(0.0, |(_, yp)| yp);
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            v_means[i] = (self.3[i] - vp_i) / bg_n;
            rhs[i] = (self.4[i] - vp_i * y_p) - bg_n * v_means[i] * y_mean;
        }
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            for j in 0..q {
                let vp_j = drop.map_or(0.0, |(s, _)| basis[j][s]);
                let cov = (self.5[i][j] - vp_i * vp_j) - bg_n * v_means[i] * v_means[j];
                mat[i][j] = if i == j { (0.05 + cov).max(0.05) } else { cov };
            }
        }
        (solve_ridge_qxq(mat, rhs, q), v_means)
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn eval_loo(&self, s_target: usize, target_pos: usize, basis: &[Vec<f64>]) -> f64 {
        let (bg_n, y_p) = ((self.2.len() - 1) as f64, self.2[target_pos]);
        let y_mean = (self.1 - y_p) / bg_n;
        let mut pred_t = self.loo_base_int(target_pos);
        let (slopes, v_means) = self.fit_slopes(bg_n, y_mean, Some((s_target, y_p)), basis);
        for (i, comp) in basis.iter().enumerate() {
            pred_t += slopes[i] * (comp[s_target] - v_means[i]);
        }
        logistic(pred_t).clamp(1e-5, 1.0 - 1e-5)
    }

    #[expect(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "cohort counts fit in f64 and 0..=d fits in u32"
    )]
    fn adjusted_rho(
        &self,
        obs: &[(usize, Fraser2JaccardRow, u32)],
        basis: &[Vec<f64>],
        prior_rho: f64,
    ) -> f64 {
        let n = obs.len() as f64;
        let (slopes, v_means) = self.fit_slopes(n, self.1 / n, None, basis);
        let (mut adj_obs, mut adj_sum) = (Vec::with_capacity(obs.len()), 0.0_f64);
        for &(s, mut r, d) in obs {
            let shift: f64 = (basis.iter().enumerate())
                .map(|(i, c)| slopes[i] * (c[s] - v_means[i]))
                .sum();
            r.jaccard = logistic(logit_clamped(r.jaccard) - shift);
            r.split_count = (r.jaccard * f64::from(d)).round().clamp(0.0, f64::from(d)) as u32;
            adj_sum += r.jaccard;
            adj_obs.push((s, r, d));
        }
        estimate_mle_rho(&adj_obs, adj_sum, prior_rho)
    }
}

/// Drop junctions with no split read in any sample (`#359` GTF zero-split rows of single-sample tables): they
/// cannot reach `|dJ| >= 0.1` and would only enlarge the BH family; the core tensor path never has them.
pub fn drop_unsplit_junctions(cohort: &mut [Vec<Fraser2JaccardRow>]) {
    let split: std::collections::BTreeSet<PackedJunctionKey> = (cohort.iter().flatten())
        .filter_map(|r| (r.split_count > 0).then_some(r.key))
        .collect();
    for rows in cohort.iter_mut() {
        rows.retain(|r| split.contains(&r.key));
    }
}

/// Run the Intron-Jaccard LOO Beta-Binomial screen; returns `(unique junctions, BH-FDR calls)`.
#[must_use]
pub fn recompute_cohort_beta_binomial(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let (uniq, tested, mut cands) = screen_cohort_rows(cohort_rows, cfg, cfg.max_fdr);
    (uniq, bh_fdr_filter(&mut cands, tested, cfg))
}

/// Test every `(sample, junction)` cell; keep cells with `p <= keep_p` (`1.0` keeps all, with
/// `p = 1` for cells failing the cheap `|delta| / |z|` prefilter). Returns `(unique, tested, cells)`.
pub(crate) fn screen_cohort_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    keep_p: f64,
) -> (usize, usize, Vec<Fraser2CohortOutlier>) {
    if cohort_rows.len() < 3 {
        return (0, 0, Vec::new());
    }
    let screen = CohortScreen::new(cohort_rows, cfg);
    let (tested, cells) = screen.cells(0..cohort_rows.len(), keep_p, |c| *c);
    (screen.csr.junctions.keys.len(), tested, cells)
}

/// A prepared cohort screen (CSR gather plus the confounder basis), so sample batches are scored
/// without redoing the shared work.
#[derive(Debug)]
pub struct CohortScreen<'a> {
    rows: &'a [Vec<Fraser2JaccardRow>],
    csr: CohortSpliceCsr,
    basis: Vec<Vec<f64>>,
    cfg: Fraser2OutlierConfig,
}

impl<'a> CohortScreen<'a> {
    /// Gather the cohort (`>= 3` samples are needed for any cell to be tested).
    #[must_use]
    pub fn new(rows: &'a [Vec<Fraser2JaccardRow>], cfg: &Fraser2OutlierConfig) -> Self {
        let csr = build_cohort_csr(rows);
        let basis = extract_csr_confounder_basis(rows, &csr, cfg);
        Self {
            rows,
            csr,
            basis,
            cfg: *cfg,
        }
    }

    /// Of each cohort sample the number of tested cells, and whether one of them is at a junction
    /// tested in at least half of the cohort. Samples without such a junction (another contig naming,
    /// say) are compared with a few others at most and add nothing to the background of the rest.
    #[must_use]
    pub fn tested_per_sample(&self) -> Vec<(usize, bool)> {
        let n = self.rows.len();
        let mut out = vec![(0, false); n];
        if n < 3 {
            return out;
        }
        let mut obs = Vec::with_capacity(n);
        for k_idx in 0..self.csr.junctions.keys.len() {
            let at = (self.rows, &self.csr);
            collect_active_samples_for_junction(at, k_idx, &self.cfg, (0, usize::MAX), &mut obs);
            if obs.len() >= 3 {
                let common = 2 * obs.len() >= n;
                for o in &obs {
                    out[o.0] = (out[o.0].0 + 1, out[o.0].1 | common);
                }
            }
        }
        out
    }

    /// `map` of each unsorted cell of the samples in `samples` with `p <= keep_p`, and how many
    /// of their cells were tested; a cell's values do not depend on how the samples are batched.
    #[must_use]
    pub fn cells<T: Send>(
        &self,
        samples: std::ops::Range<usize>,
        keep_p: f64,
        map: impl Fn(&Fraser2CohortOutlier) -> T + Sync,
    ) -> (usize, Vec<T>) {
        if self.rows.len() < 3 {
            return (0, Vec::new());
        }
        let total = self.csr.junctions.keys.len();
        let chunk_outs: Vec<(usize, Vec<T>)> = (0..total.div_ceil(2_048))
            .into_par_iter()
            .map(|c| {
                let keys = (c * 2_048)..((c + 1) * 2_048).min(total);
                let (n, v) = eval_key_chunk(self, keys, &samples, keep_p);
                (n, v.iter().map(&map).collect())
            })
            .collect();
        let tested = chunk_outs.iter().map(|(cnt, _)| *cnt).sum();
        let mut cells = Vec::with_capacity(chunk_outs.iter().map(|(_, v)| v.len()).sum());
        cells.extend(chunk_outs.into_iter().flat_map(|(_, v)| v));
        (tested, cells)
    }
}

/// Beta-binomial z-score of a deviation `delta` from the mean `mu` over `denom` reads.
fn cell_z(delta: f64, mu: f64, denom: u32, rho: f64) -> f64 {
    let d_f = f64::from(denom);
    let var_bb = mu * (1.0 - mu) * (1.0 + (d_f - 1.0) * rho) / d_f;
    delta / var_bb.sqrt().max(1e-9)
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn eval_junction_obs(
    obs: &[(usize, Fraser2JaccardRow, u32)],
    j_sum: f64,
    (cfg, basis, samples): (&Fraser2OutlierConfig, &[Vec<f64>], &std::ops::Range<usize>),
    keep_p: f64,
    candidates: &mut Vec<Fraser2CohortOutlier>,
) -> usize {
    let (prior_rho, n_loo) = (
        cfg.rho_dispersion.clamp(MIN_RHO, 0.99),
        (obs.len() - 1) as f64,
    );
    let svd_stats =
        (!basis.is_empty() && obs.len() >= 4).then(|| JunctionSvdStats::build(obs, basis));
    let (mut tested_cnt, mut cached_rho) = (0usize, None);
    for (pos, &(sample_idx, row, total_denom)) in obs.iter().enumerate() {
        if !samples.contains(&sample_idx) {
            continue;
        }
        tested_cnt += 1;
        let mu_loo = svd_stats.as_ref().map_or_else(
            || ((j_sum - row.jaccard) / n_loo).clamp(1e-5, 1.0 - 1e-5),
            |st| st.eval_loo(sample_idx, pos, basis),
        );
        let delta = row.jaccard - mu_loo;
        // `|z|` falls with `rho`: below 2 at the smallest one, `p` is 1 and the cell is dropped.
        if keep_p < 1.0
            && delta.abs() < cfg.min_delta_jaccard
            && cell_z(delta, mu_loo, total_denom, MIN_RHO).abs() < 2.0
        {
            continue;
        }
        let rho = *cached_rho.get_or_insert_with(|| {
            svd_stats.as_ref().map_or_else(
                || estimate_mle_rho(obs, j_sum, prior_rho),
                |st| st.adjusted_rho(obs, basis, prior_rho),
            )
        });
        let z_score = cell_z(delta, mu_loo, total_denom, rho);
        let p_value = if delta.abs() < cfg.min_delta_jaccard && z_score.abs() < 2.0 {
            1.0
        } else {
            exact_beta_binomial_two_sided_p(row.split_count, total_denom, mu_loo, rho)
        };
        if p_value <= keep_p {
            candidates.push(Fraser2CohortOutlier {
                sample_idx,
                row,
                total_denom,
                cohort_mean_jaccard: mu_loo,
                delta_jaccard: delta,
                z_score,
                p_value,
                padj_fdr: 1.0,
            });
        }
    }
    tested_cnt
}

fn eval_key_chunk(
    screen: &CohortScreen<'_>,
    k_range: std::ops::Range<usize>,
    samples: &std::ops::Range<usize>,
    keep_p: f64,
) -> (usize, Vec<Fraser2CohortOutlier>) {
    let (mut tested_cnt, mut candidates, mut obs) =
        (0usize, Vec::new(), Vec::with_capacity(screen.rows.len()));
    for k_idx in k_range {
        let at = (screen.rows, &screen.csr);
        let j_sum =
            collect_active_samples_for_junction(at, k_idx, &screen.cfg, (0, usize::MAX), &mut obs);
        if obs.len() >= 3 && obs.iter().any(|o| samples.contains(&o.0)) {
            let ctx = (&screen.cfg, screen.basis.as_slice(), samples);
            tested_cnt += eval_junction_obs(&obs, j_sum, ctx, keep_p, &mut candidates);
        }
    }
    (tested_cnt, candidates)
}

#[expect(clippy::cast_precision_loss, reason = "test count fits in f64")]
fn bh_fdr_filter(
    candidates: &mut [Fraser2CohortOutlier],
    total_tested: usize,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2CohortOutlier> {
    candidates.sort_unstable_by(|a, b| {
        a.p_value
            .total_cmp(&b.p_value)
            .then_with(|| (a.sample_idx, a.row.key).cmp(&(b.sample_idx, b.row.key)))
    });
    let (m_f, mut prev_fdr) = (total_tested.max(candidates.len()) as f64, 1.0_f64);
    for (rank_0b, item) in candidates.iter_mut().enumerate().rev() {
        prev_fdr = prev_fdr.min((item.p_value * m_f / ((rank_0b + 1) as f64)).min(1.0));
        item.padj_fdr = prev_fdr;
    }
    candidates
        .iter()
        .copied()
        .filter(|o| o.padj_fdr <= cfg.max_fdr && o.delta_jaccard.abs() >= cfg.min_delta_jaccard)
        .collect()
}

#[cfg(test)]
#[path = "splicing_cohort_tests.rs"]
mod tests;
