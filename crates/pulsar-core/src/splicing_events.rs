//! `Outrigger`-style CSR local splice-graph motif extraction (`SE` and `MXE` `Psi`).

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::phasing_indel::{estimate_beta_binomial_rho, exact_beta_binomial_two_sided_p};
use crate::quant::evaluate_junction_cohort_loo;
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey,
    ReducedSpliceTensor, SpliceStrand,
};

/// `Outrigger` Skipped Exon (`SE`) cassette triad event and inclusion `Psi`.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct SkippedExonEvent {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub cassette_start: u32,
    pub cassette_end: u32,
    pub downstream_acceptor: u32,
    pub inc1_count: u32,
    pub inc2_count: u32,
    pub skip_count: u32,
    pub psi: f64,
}

/// `Outrigger` Mutually Exclusive Exons (`MXE`) quartet event and Exon-A `Psi`.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct MutuallyExclusiveExonEvent {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub exon_a_start: u32,
    pub exon_a_end: u32,
    pub exon_b_start: u32,
    pub exon_b_end: u32,
    pub downstream_acceptor: u32,
    pub path_a_count: u32,
    pub path_b_count: u32,
    pub psi: f64,
}

/// Extracted `Outrigger` local alternative-splicing events across a [`ReducedSpliceTensor`].
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct OutriggerEventSummary {
    pub skipped_exons: Vec<SkippedExonEvent>,
    pub mutually_exclusive_exons: Vec<MutuallyExclusiveExonEvent>,
}

type EdgeList = Vec<(u32, u32)>; // (acceptor_pos, split_count)
type EdgePair<'a> = (&'a [(u32, u32)], &'a [(u32, u32)]);

/// Extract all `Outrigger` `SE` and `MXE` alternative splicing events with cassette exons `<= max_exon_len`.
#[must_use]
pub fn extract_outrigger_se_mxe(
    tensor: &ReducedSpliceTensor,
    max_exon_len: u32,
) -> OutriggerEventSummary {
    let mut adj_by_group: FxHashMap<(u8, SpliceStrand), FxHashMap<u32, EdgeList>> =
        FxHashMap::default();
    for (&k, acc) in &tensor.junctions {
        if acc.split == 0 {
            continue;
        }
        adj_by_group
            .entry((k.chrom_id(), k.strand()))
            .or_default()
            .entry(k.donor_pos())
            .or_default()
            .push((k.acceptor_pos(), acc.split));
    }
    let mut summary = OutriggerEventSummary::default();
    let mut groups: Vec<(u8, SpliceStrand)> = adj_by_group.keys().copied().collect();
    groups.sort_unstable();
    for grp in groups {
        if let Some(adj) = adj_by_group.get_mut(&grp) {
            let donors = sort_group_adjacency(adj);
            scan_group_se(grp, adj, &donors, max_exon_len, &mut summary.skipped_exons);
            scan_group_mxe(
                grp,
                adj,
                &donors,
                max_exon_len,
                &mut summary.mutually_exclusive_exons,
            );
        }
    }
    summary
}

fn sort_group_adjacency(adj: &mut FxHashMap<u32, EdgeList>) -> Vec<u32> {
    for edges in adj.values_mut() {
        edges.sort_unstable_by_key(|&(a, _)| a);
    }
    let mut donors: Vec<u32> = adj.keys().copied().collect();
    donors.sort_unstable();
    donors
}

fn scan_group_se(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_len: u32,
    out: &mut Vec<SkippedExonEvent>,
) {
    for &d1 in donors {
        let Some(edges_d1) = adj.get(&d1).filter(|e| e.len() >= 2) else {
            continue;
        };
        for (i, &(a1, n1)) in edges_d1.iter().enumerate() {
            for &(a2, ns) in &edges_d1[i + 1..] {
                find_se_cassette_for_pair(grp, adj, donors, max_len, (d1, a1, n1, a2, ns), out);
            }
        }
    }
}

#[expect(clippy::too_many_arguments, reason = "internal SE triad match helper")]
fn find_se_cassette_for_pair(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    pair: (u32, u32, u32, u32, u32),
    out: &mut Vec<SkippedExonEvent>,
) {
    let (d1, a1, n_in1, a2, n_skip) = pair;
    let start_idx = donors.partition_point(|&d| d <= a1);
    for &d2 in &donors[start_idx..] {
        if d2 >= a2
            || (d2 - a1) > max_exon_len
            || has_internal_intron(adj, &donors[start_idx..], d2)
        {
            break;
        }
        let Some(edges_d2) = adj.get(&d2) else {
            continue;
        };
        if let Ok(pos) = edges_d2.binary_search_by_key(&a2, |&(acc, _)| acc) {
            let n_in2 = edges_d2[pos].1;
            let inc_mean = f64::midpoint(f64::from(n_in1), f64::from(n_in2));
            let denom = inc_mean + f64::from(n_skip);
            let psi = if denom > 0.0 { inc_mean / denom } else { 0.0 };
            out.push(SkippedExonEvent {
                chrom_id: grp.0,
                strand: grp.1,
                upstream_donor: d1,
                cassette_start: a1,
                cassette_end: d2,
                downstream_acceptor: a2,
                inc1_count: n_in1,
                inc2_count: n_in2,
                skip_count: n_skip,
                psi,
            });
        }
    }
}

fn scan_group_mxe(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_len: u32,
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    for &d1 in donors {
        let Some(edges_d1) = adj.get(&d1).filter(|e| e.len() >= 2) else {
            continue;
        };
        for (i, &(a1, c1)) in edges_d1.iter().enumerate() {
            for &(a2, ca) in &edges_d1[i + 1..] {
                find_mxe_for_acceptors(grp, adj, donors, max_len, (d1, a1, c1, a2, ca), out);
            }
        }
    }
}

#[inline]
fn has_internal_intron(
    adj: &FxHashMap<u32, EdgeList>,
    donors_after_start: &[u32],
    exon_end: u32,
) -> bool {
    donors_after_start
        .iter()
        .take_while(|&&dx| dx < exon_end)
        .any(|dx| {
            adj.get(dx)
                .and_then(|e| e.first())
                .is_some_and(|&(acc, _)| acc <= exon_end)
        })
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal MXE quartet match helper"
)]
fn find_mxe_for_acceptors(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    branches: (u32, u32, u32, u32, u32),
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    let (d1, a1, cnt_first, a2, cnt_alt) = branches;
    let idx_a = donors.partition_point(|&d| d <= a1);
    let idx_b = donors.partition_point(|&d| d <= a2);
    let end_b = donors[idx_b..]
        .iter()
        .take_while(|&&d2p| {
            (d2p - a2) <= max_exon_len && !has_internal_intron(adj, &donors[idx_b..], d2p)
        })
        .count();

    for &d1p in &donors[idx_a..] {
        if d1p >= a2 || (d1p - a1) > max_exon_len || has_internal_intron(adj, &donors[idx_a..], d1p)
        {
            break;
        }
        let Some(edges_a) = adj.get(&d1p) else {
            continue;
        };
        if edges_a.binary_search_by_key(&a2, |&(acc, _)| acc).is_ok() {
            continue;
        }
        for &d2p in &donors[idx_b..idx_b + end_b] {
            let Some(eb) = adj.get(&d2p) else {
                continue;
            };
            emit_common_mxe_acceptors(
                grp,
                (d1, a1, d1p, a2, d2p),
                (cnt_first, cnt_alt),
                (edges_a, eb),
                out,
            );
        }
    }
}

fn emit_common_mxe_acceptors(
    grp: (u8, SpliceStrand),
    coords: (u32, u32, u32, u32, u32),
    in_counts: (u32, u32),
    out_edges: EdgePair<'_>,
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    let (d1, a1, d1p, a2, d2p) = coords;
    let (cnt_first, cnt_alt) = in_counts;
    let (edges_a, edges_b) = out_edges;
    for &(a3, cnt_down_first) in edges_a {
        if a3 <= d2p {
            continue;
        }
        if let Ok(pos) = edges_b.binary_search_by_key(&a3, |&(acc, _)| acc) {
            let cnt_down_alt = edges_b[pos].1;
            let sum_a = cnt_first + cnt_down_first;
            let sum_b = cnt_alt + cnt_down_alt;
            let denom = f64::from(sum_a) + f64::from(sum_b);
            let psi = if denom > 0.0 {
                f64::from(sum_a) / denom
            } else {
                0.0
            };
            out.push(MutuallyExclusiveExonEvent {
                chrom_id: grp.0,
                strand: grp.1,
                upstream_donor: d1,
                exon_a_start: a1,
                exon_a_end: d1p,
                exon_b_start: a2,
                exon_b_end: d2p,
                downstream_acceptor: a3,
                path_a_count: sum_a,
                path_b_count: sum_b,
                psi,
            });
        }
    }
}

/// Clamped logit transform `ln(p / (1 - p))` with `p in [1e-3, 1 - 1e-3]`.
#[inline]
#[must_use]
pub fn logit_clamped(p: f64) -> f64 {
    let c = p.clamp(1e-3, 1.0 - 1e-3);
    (c / (1.0 - c)).ln()
}

/// Clamped logistic inverse-link `1 / (1 + exp(-x))` with `x in [-12, 12]`.
#[inline]
#[must_use]
pub fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + (-x.clamp(-12.0, 12.0)).exp())
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn build_robust_logit_row(obs: &[(Fraser2JaccardRow, u32)], min_cov: u32) -> Option<Vec<f64>> {
    let mut cov_logits: Vec<f64> = obs
        .iter()
        .filter(|&&(_, d)| d >= min_cov)
        .map(|&(r, _)| logit_clamped(r.jaccard))
        .collect();
    if cov_logits.len() < 6 {
        return None;
    }
    cov_logits.sort_by(f64::total_cmp);
    if cov_logits.last().copied().unwrap_or(0.0) - cov_logits[0] < 0.20 {
        return None;
    }
    let mid = cov_logits.len() >> 1;
    let med = f64::midpoint(
        cov_logits[mid - usize::from(cov_logits.len().is_multiple_of(2))],
        cov_logits[mid],
    );
    let mut row: Vec<f64> = obs
        .iter()
        .map(|&(r, d)| {
            if d >= min_cov {
                (logit_clamped(r.jaccard) - med).clamp(-2.5, 2.5)
            } else {
                0.0
            }
        })
        .collect();
    let mean = row.iter().sum::<f64>() / (row.len() as f64);
    for v in &mut row {
        *v -= mean;
    }
    Some(row)
}

/// Deflate one top eigenvector from `n x n` Gram matrix via 32-step power iteration.
pub fn power_iter_svd_vec(gram: &mut [f64], n: usize, prev_vecs: &[Vec<f64>]) -> (f64, Vec<f64>) {
    let mut v: Vec<f64> = (0..n)
        .map(|i| {
            #[expect(clippy::cast_precision_loss, reason = "index fits in f64")]
            let idx_f = (i + 1) as f64;
            (idx_f * 1.375).sin() + gram[i * n + i].max(0.0).sqrt()
        })
        .collect();
    let (mut lambda, mut next) = (0.0_f64, vec![0.0_f64; n]);
    for _ in 0..32 {
        for (r, dst) in next.iter_mut().enumerate() {
            *dst = gram[r * n..(r + 1) * n]
                .iter()
                .zip(&v)
                .map(|(&g, &x)| g * x)
                .sum();
        }
        for pv in prev_vecs {
            let dot: f64 = next.iter().zip(pv).map(|(&a, &b)| a * b).sum();
            for (dst, &p) in next.iter_mut().zip(pv) {
                *dst -= dot * p;
            }
        }
        let norm = next.iter().map(|&x| x * x).sum::<f64>().sqrt();
        if norm <= 1e-12 {
            return (0.0, vec![0.0; n]);
        }
        lambda = norm;
        for (dst, &src) in v.iter_mut().zip(&next) {
            *dst = src / norm;
        }
    }
    for r in 0..n {
        for c in 0..n {
            gram[r * n + c] -= lambda * v[r] * v[c];
        }
        gram[r * n + r] = gram[r * n + r].max(0.0);
    }
    (lambda, v)
}

/// Solve a `dim x dim` positive-definite ridge linear system (`dim <= N`) via Gaussian elimination.
#[must_use]
pub fn solve_ridge_qxq<const N: usize>(
    mut gram: [[f64; N]; N],
    mut rhs: [f64; N],
    dim: usize,
) -> [f64; N] {
    let d = dim.min(N);
    for row in 0..d {
        let pivot = gram[row][row].max(1e-9);
        let row_vals = gram[row];
        for sub in (row + 1)..d {
            let fac = gram[sub][row] / pivot;
            rhs[sub] -= fac * rhs[row];
            for (dst, &rv) in gram[sub][row..d].iter_mut().zip(&row_vals[row..d]) {
                *dst -= fac * rv;
            }
        }
    }
    let mut sol = [0.0_f64; N];
    for row in (0..d).rev() {
        let dot: f64 = gram[row][(row + 1)..d]
            .iter()
            .zip(&sol[(row + 1)..d])
            .map(|(&m_v, &x_v)| m_v * x_v)
            .sum();
        sol[row] = (rhs[row] - dot) / gram[row][row].max(1e-9);
    }
    sol
}

/// Extract FRASER 2.0 low-rank logit-autoencoder / SVD latent batch confounder basis `V_q`
/// by streaming junctions into an `O(N^2)` Gram matrix without storing `O(J * N)` rows.
#[expect(clippy::cast_precision_loss, reason = "matrix dimensions fit in f64")]
pub(crate) fn extract_confounder_basis_streaming(
    keys: &[PackedJunctionKey],
    n_samples: usize,
    min_cov: u32,
    obs_buf: &mut Vec<(Fraser2JaccardRow, u32)>,
    fill_obs: &mut impl FnMut(PackedJunctionKey, &mut Vec<(Fraser2JaccardRow, u32)>),
) -> Vec<Vec<f64>> {
    if n_samples < 6 || keys.len() < 6 {
        return Vec::new();
    }
    let mut gram = vec![0.0_f64; n_samples * n_samples];
    let mut j_used = 0usize;
    for &key in keys {
        obs_buf.clear();
        fill_obs(key, obs_buf);
        let Some(row) = build_robust_logit_row(obs_buf, min_cov) else {
            continue;
        };
        j_used += 1;
        for r in 0..n_samples {
            let yr = row[r];
            let g_row = &mut gram[r * n_samples..(r + 1) * n_samples];
            for (dst, &yc) in g_row.iter_mut().zip(&row) {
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
    for _ in 0..(n_samples >> 2).clamp(1, 5) {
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

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn predict_loo_svd_logits(
    bg_logits: &[(usize, f64)],
    basis: &[Vec<f64>],
    n_samples: usize,
) -> Vec<f64> {
    let mut sorted: Vec<f64> = bg_logits.iter().map(|&(_, x)| x).collect();
    sorted.sort_by(f64::total_cmp);
    let mid = sorted.len() >> 1;
    let med = f64::midpoint(
        sorted[mid - usize::from(sorted.len().is_multiple_of(2))],
        sorted[mid],
    );
    let y_win: Vec<(usize, f64)> = bg_logits
        .iter()
        .map(|&(idx, x)| (idx, (x - med).clamp(-2.5, 2.5)))
        .collect();
    let bg_n = y_win.len() as f64;
    let y_mean = y_win.iter().map(|&(_, y)| y).sum::<f64>() / bg_n;
    let (q, mut v_means) = (basis.len().min(5), [0.0_f64; 5]);
    let (mut gram, mut rhs) = ([[0.0_f64; 5]; 5], [0.0_f64; 5]);
    for (k, comp) in basis[..q].iter().enumerate() {
        v_means[k] = y_win.iter().map(|&(idx, _)| comp[idx]).sum::<f64>() / bg_n;
        gram[k][k] = 0.05;
    }
    for &(idx, y) in &y_win {
        let dy = y - y_mean;
        for r in 0..q {
            let dvr = basis[r][idx] - v_means[r];
            rhs[r] += dvr * dy;
            for c in 0..q {
                gram[r][c] += dvr * (basis[c][idx] - v_means[c]);
            }
        }
    }
    let slopes = solve_ridge_qxq(gram, rhs, q);
    let mut preds = vec![med + y_mean; n_samples];
    for (m, p) in preds.iter_mut().enumerate() {
        for (k, comp) in basis[..q].iter().enumerate() {
            *p += slopes[k] * (comp[m] - v_means[k]);
        }
    }
    preds
}

fn evaluate_junction_svd_loo(
    obs: &[(Fraser2JaccardRow, u32)],
    basis: &[Vec<f64>],
    cfg: &Fraser2OutlierConfig,
    tested: &mut Vec<Fraser2CohortOutlier>,
) {
    let valid_cnt = obs.iter().filter(|&&(_, d)| d >= cfg.min_coverage).count();
    if valid_cnt < 3 {
        return;
    }
    let mut bg_logits = Vec::with_capacity(valid_cnt);
    let mut bg_adj = Vec::with_capacity(valid_cnt);
    for (sample_idx, &(row, denom)) in obs.iter().enumerate() {
        if denom < cfg.min_coverage {
            continue;
        }
        bg_logits.clear();
        for (s_idx, &(r_s, d_s)) in obs.iter().enumerate() {
            if s_idx != sample_idx && d_s >= cfg.min_coverage {
                bg_logits.push((s_idx, logit_clamped(r_s.jaccard)));
            }
        }
        if bg_logits.len() < 2 {
            continue;
        }
        let preds = predict_loo_svd_logits(&bg_logits, basis, obs.len());
        let pred_i = preds[sample_idx];
        let mu = logistic(pred_i);
        bg_adj.clear();
        for &(s_idx, logit_s) in &bg_logits {
            let d_s = obs[s_idx].1;
            let adj_j = logistic(pred_i + (logit_s - preds[s_idx]));
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "clamped in 0..=d_s"
            )]
            let adj_k = (adj_j * f64::from(d_s)).round().clamp(0.0, f64::from(d_s)) as u32;
            bg_adj.push((adj_k, d_s, adj_j));
        }
        let rho = estimate_beta_binomial_rho(&bg_adj, cfg.rho_dispersion);
        let p_hat = mu.clamp(1e-4, 1.0 - 1e-4);
        let n_f = f64::from(denom);
        let delta = row.jaccard - mu;
        let var_bb = p_hat * (1.0 - p_hat) * (1.0 + (n_f - 1.0) * rho) / n_f;
        let z = delta / var_bb.sqrt().max(1e-9);
        let p_value = exact_beta_binomial_two_sided_p(row.split_count.min(denom), denom, mu, rho);
        tested.push(Fraser2CohortOutlier {
            sample_idx,
            row,
            total_denom: denom,
            cohort_mean_jaccard: mu,
            delta_jaccard: delta,
            z_score: z,
            p_value,
            padj_fdr: 1.0,
        });
    }
}

/// Evaluate a cohort of junction keys using FRASER 2.0 streaming SVD latent confounder regression
/// when multi-junction batch factors exist, falling back to exact LOO Beta-Binomial when `q = 0`.
pub(crate) fn evaluate_cohort_keys_with_svd(
    keys: &[PackedJunctionKey],
    n_samples: usize,
    cfg: &Fraser2OutlierConfig,
    tested: &mut Vec<Fraser2CohortOutlier>,
    mut fill_obs: impl FnMut(PackedJunctionKey, &mut Vec<(Fraser2JaccardRow, u32)>),
) {
    let mut obs = Vec::with_capacity(n_samples);
    let basis = extract_confounder_basis_streaming(
        keys,
        n_samples,
        cfg.min_coverage,
        &mut obs,
        &mut fill_obs,
    );
    for &key in keys {
        obs.clear();
        fill_obs(key, &mut obs);
        if basis.is_empty() {
            evaluate_junction_cohort_loo(&obs, cfg, tested);
        } else {
            evaluate_junction_svd_loo(&obs, &basis, cfg, tested);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::recompute_cohort_leave_one_out_beta_binomial;

    fn make_row(junc_idx: u32, split: u32, denom: u32) -> Fraser2JaccardRow {
        let donor = 1_024 + (junc_idx << 10);
        let key = PackedJunctionKey::new(0, donor, donor + 400, SpliceStrand::Forward)
            .unwrap_or(PackedJunctionKey(0));
        let (h1_alt_count, h2_ref_count, unsplit_acceptor) = (0, 0, 0);
        Fraser2JaccardRow {
            key,
            split_count: split,
            h1_alt_count,
            h2_ref_count,
            donor_split_sum: split,
            acceptor_split_sum: split,
            unsplit_donor: denom.saturating_sub(split),
            unsplit_acceptor,
            jaccard: (f64::from(split) + 0.1) / (f64::from(denom) + 0.2),
        }
    }

    fn call_coords(calls: &[Fraser2CohortOutlier]) -> Vec<(usize, u32)> {
        calls
            .iter()
            .map(|o| (o.sample_idx, (o.row.key.donor_pos() - 1_024) >> 10))
            .collect()
    }

    fn unadj_coords(cohort: &[Vec<Fraser2JaccardRow>], n_tests: f64) -> Vec<(usize, u32)> {
        let (cfg, mut tested) = (Fraser2OutlierConfig::default(), Vec::new());
        for j in 0..cohort[0].len() {
            let obs: Vec<_> = cohort.iter().map(|r| (r[j], 100u32)).collect();
            evaluate_junction_cohort_loo(&obs, &cfg, &mut tested);
        }
        tested.retain(|o| {
            o.p_value * n_tests <= cfg.max_fdr && o.delta_jaccard.abs() >= cfg.min_delta_jaccard
        });
        call_coords(&tested)
    }

    #[test]
    fn fraser2_svd_confounder_regression_and_single_batch() {
        let cfg = Fraser2OutlierConfig::default();
        let mut mb: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 12];
        for j in 0..16u32 {
            for (s, rows) in mb.iter_mut().enumerate() {
                let b = [90, 62, 88]
                    [usize::from(s >= 6) + usize::from(j >= 12) * (2 - usize::from(s >= 6))];
                let sp = match (s, j) {
                    (0, 0) => 50,
                    (7, 1) => 94,
                    _ => b,
                };
                rows.push(make_row(j, sp, 100));
            }
        }
        assert!(!unadj_coords(&mb, 192.0).contains(&(7, 1)));
        let svd_hits = call_coords(&recompute_cohort_leave_one_out_beta_binomial(&mb, &cfg));
        assert!(svd_hits.contains(&(0, 0)) && svd_hits.contains(&(7, 1)) && svd_hits.len() == 2);

        let mut single: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 10];
        for j in 0..10u32 {
            for (s, rows) in single.iter_mut().enumerate() {
                let b = 90 + (u32::try_from(s).unwrap_or(0) & 1);
                rows.push(make_row(j, if (s, j) == (0, 0) { 42 } else { b }, 100));
            }
        }
        let mut obs = Vec::new();
        let keys: Vec<_> = single[0].iter().map(|r| r.key).collect();
        let mut fill = |k: PackedJunctionKey, buf: &mut Vec<(Fraser2JaccardRow, u32)>| {
            for s in &single {
                if let Some(&r) = s.iter().find(|r| r.key == k) {
                    buf.push((r, 100));
                }
            }
        };
        let b =
            extract_confounder_basis_streaming(&keys, 10, cfg.min_coverage, &mut obs, &mut fill);
        let single_out = recompute_cohort_leave_one_out_beta_binomial(&single, &cfg);
        assert_eq!((b.len(), single_out.len()), (0, 1));
    }

    #[test]
    fn fraser2_svd_three_regime_benchmark_comparison() {
        let (cfg, mut cohort) = (Fraser2OutlierConfig::default(), vec![Vec::new(); 30]);
        let tp = [(0, 0), (8, 1), (15, 2), (22, 3), (4, 4), (27, 5)];
        let tp_sp = [54u32, 52, 36, 94, 55, 93];
        for j in 0..24u32 {
            for (s, rows) in cohort.iter_mut().enumerate() {
                let grp = usize::from(s >= 10) + usize::from(s >= 20);
                let b = [92, 76, 58, 88][if j >= 18 { 3 } else { grp }];
                let sp = tp.iter().position(|&x| x == (s, j)).map_or(b, |i| tp_sp[i]);
                rows.push(make_row(j, sp, 100));
            }
        }
        let unadj = unadj_coords(&cohort, 720.0);
        let svd_calls = call_coords(&recompute_cohort_leave_one_out_beta_binomial(&cohort, &cfg));
        assert!(tp.iter().filter(|&&x| unadj.contains(&x)).count() < 6 && svd_calls.len() == 6);
        assert!(tp.iter().all(|x| svd_calls.contains(x)));
        let mut g = vec![4.0, 2.0, 0.0, 2.0, 3.0, 1.0, 0.0, 1.0, 2.0];
        let (_, v0) = power_iter_svd_vec(&mut g, 3, &[]);
        let (_, v1) = power_iter_svd_vec(&mut g, 3, std::slice::from_ref(&v0));
        assert!(v0.iter().zip(&v1).map(|(a, b)| a * b).sum::<f64>().abs() < 1e-12);
    }
}
