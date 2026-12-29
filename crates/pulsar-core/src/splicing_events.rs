//! `Outrigger`-style CSR local splice-graph motif extraction (`SE` and `MXE` `Psi`).

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::fmath;
use crate::splicing::{ReducedSpliceTensor, SpliceStrand};

/// `Outrigger`-style Skipped Exon (`SE`) cassette triad event and inclusion `Psi`.
///
/// # Coordinate Conventions
/// All coordinates (`upstream_donor`, `cassette_start`, `cassette_end`, `downstream_acceptor`)
/// are 0-based in ascending genomic order (`upstream_donor < cassette_start < cassette_end < downstream_acceptor`);
/// introns and the cassette are half-open, so `cassette_end` is the first base of the second intron,
/// regardless of strand (`+`, `-`, or unknown).
///
/// On the minus strand (`SpliceStrand::Reverse`), biological transcription proceeds in the
/// reverse genomic direction: the biological 5' splice site (donor) is at the higher coordinate
/// and the 3' splice site (acceptor) is at the lower coordinate. Downstream consumers comparing
/// against transcript-oriented tools (e.g. `Outrigger`, `rMATS`, `SUPPA2`) must account for
/// this genomic-order convention when mapping donor/acceptor roles on the minus strand.
///
/// `psi` is defined as the cassette inclusion ratio:
/// `inc_mean / (inc_mean + skip_count)`, where `inc_mean = (inc1 + inc2) / 2.0`.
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
///
/// # Coordinate Conventions
/// Coordinates (`upstream_donor`, `exon_a_*`, `exon_b_*`, `downstream_acceptor`) are 0-based,
/// half-open and in ascending genomic order (`upstream_donor < exon_a_start < exon_a_end < exon_b_start < exon_b_end < downstream_acceptor`).
///
/// On the minus strand (`SpliceStrand::Reverse`), Exon A precedes Exon B in ascending genomic
/// coordinates, which corresponds to the biologically downstream exon in transcript orientation.
/// `psi` represents the relative inclusion ratio of path A (`exon_a`):
/// `path_a_count / (path_a_count + path_b_count)`.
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

fn valid_exon_end_donors<'a>(
    adj: &FxHashMap<u32, EdgeList>,
    donors: &'a [u32],
    exon_start: u32,
    max_len: u32,
) -> &'a [u32] {
    let rest = &donors[donors.partition_point(|&d| d <= exon_start)..];
    let (mut min_acc, mut len) = (u32::MAX, 0usize);
    for &d in rest {
        if d - exon_start > max_len || d >= min_acc {
            break;
        }
        len += 1;
        if let Some(&(acc, _)) = adj.get(&d).and_then(|e| e.first()) {
            min_acc = min_acc.min(acc);
        }
    }
    &rest[..len]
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
            let d2_cands = valid_exon_end_donors(adj, donors, a1, max_len);
            for &(a2, ns) in &edges_d1[i + 1..] {
                find_se_cassette_for_pair(grp, adj, d2_cands, (d1, a1, n1, a2, ns), out);
            }
        }
    }
}

fn find_se_cassette_for_pair(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    d2_cands: &[u32],
    pair: (u32, u32, u32, u32, u32),
    out: &mut Vec<SkippedExonEvent>,
) {
    let (d1, a1, n_in1, a2, n_skip) = pair;
    for &d2 in d2_cands {
        if d2 >= a2 {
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
            let d1p_cands = valid_exon_end_donors(adj, donors, a1, max_len);
            for &(a2, ca) in &edges_d1[i + 1..] {
                let d2p_cands = valid_exon_end_donors(adj, donors, a2, max_len);
                find_mxe_for_acceptors(grp, adj, (d1p_cands, d2p_cands), (d1, a1, c1, a2, ca), out);
            }
        }
    }
}

fn find_mxe_for_acceptors(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    (d1p_cands, d2p_cands): (&[u32], &[u32]),
    branches: (u32, u32, u32, u32, u32),
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    let (d1, a1, cnt_first, a2, cnt_alt) = branches;
    for &d1p in d1p_cands {
        if d1p >= a2 {
            break;
        }
        let Some(edges_a) = adj.get(&d1p) else {
            continue;
        };
        if edges_a.binary_search_by_key(&a2, |&(acc, _)| acc).is_ok() {
            continue;
        }
        for &d2p in d2p_cands {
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
            let sum_a = cnt_first.saturating_add(cnt_down_first);
            let sum_b = cnt_alt.saturating_add(cnt_down_alt);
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
    fmath::ln(c / (1.0 - c))
}

/// Clamped logistic inverse-link `1 / (1 + exp(-x))` with `x in [-12, 12]`.
#[inline]
#[must_use]
pub fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + fmath::exp(-x.clamp(-12.0, 12.0)))
}

/// Deflate one top eigenvector from `n x n` Gram matrix via power iteration (Rayleigh quotient).
pub fn power_iter_svd_vec(gram: &mut [f64], n: usize, prev_vecs: &[Vec<f64>]) -> (f64, Vec<f64>) {
    let mut v: Vec<f64> = (0..n)
        .map(|i| {
            #[expect(clippy::cast_precision_loss, reason = "index fits in f64")]
            let idx_f = (i + 1) as f64;
            fmath::sin(idx_f * 1.375) + gram[i * n + i].max(0.0).sqrt()
        })
        .collect();
    let v0_norm = v.iter().map(|&x| x * x).sum::<f64>().sqrt();
    if v0_norm > 1e-12 {
        for x in &mut v {
            *x /= v0_norm;
        }
    }
    let mut next = vec![0.0_f64; n];
    for _ in 0..64 {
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
        // Check chord residual `||u - sign*v||^2` (`1 - cos(theta)` stalls at `theta ~ 1e-6`).
        let dot: f64 = v.iter().zip(&next).map(|(&a, &b)| a * b).sum();
        let (sign, mut diff_sq) = (dot.signum(), 0.0_f64);
        for (dst, &src) in v.iter_mut().zip(&next) {
            let u = src / norm;
            diff_sq += (u - sign * *dst).powi(2);
            *dst = u;
        }
        if diff_sq <= 1e-28 {
            break;
        }
    }
    let lambda: f64 = (0..n)
        .map(|r| {
            let gv: f64 = gram[r * n..(r + 1) * n]
                .iter()
                .zip(&v)
                .map(|(&g, &x)| g * x)
                .sum();
            v[r] * gv
        })
        .sum();
    for r in 0..n {
        for c in 0..n {
            gram[r * n + c] -= lambda * v[r] * v[c];
        }
        gram[r * n + r] = gram[r * n + r].max(0.0);
    }
    (lambda, v)
}

/// Solve a `dim x dim` positive-definite ridge linear system (`dim <= N`) in place.
#[must_use]
pub(crate) fn solve_ridge_qxq_mut<const N: usize>(
    gram: &mut [[f64; N]; N],
    rhs: &mut [f64; N],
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

/// Solve a `dim x dim` positive-definite ridge linear system (`dim <= N`) via Gaussian elimination.
#[must_use]
pub fn solve_ridge_qxq<const N: usize>(
    mut gram: [[f64; N]; N],
    mut rhs: [f64; N],
    dim: usize,
) -> [f64; N] {
    solve_ridge_qxq_mut(&mut gram, &mut rhs, dim)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn power_iteration_deflates_to_orthogonal_vectors() {
        let mut g = vec![4.0, 2.0, 0.0, 2.0, 3.0, 1.0, 0.0, 1.0, 2.0];
        let (_, v0) = power_iter_svd_vec(&mut g, 3, &[]);
        let (_, v1) = power_iter_svd_vec(&mut g, 3, std::slice::from_ref(&v0));
        assert!(v0.iter().zip(&v1).map(|(a, b)| a * b).sum::<f64>().abs() < 1e-12);
    }

    #[test]
    fn power_iteration_uses_signed_rayleigh_quotient_and_converges_on_close_spectrum() {
        // Negative eigenvalue matrix: Rayleigh quotient must report negative lambda instead of +norm.
        let mut neg = vec![-3.0, 0.0, 0.0, -1.0];
        let (lam_neg, _) = power_iter_svd_vec(&mut neg, 2, &[]);
        assert!((lam_neg + 3.0).abs() < 1e-6, "lam_neg={lam_neg}");

        // Tight spectral gap (0.95) needs >32 iterations to reach high accuracy.
        let mut tight = vec![1.0, 0.0, 0.0, 0.95];
        let (lam_top, v_top) = power_iter_svd_vec(&mut tight, 2, &[]);
        assert!((lam_top - 1.0).abs() < 1e-3 && v_top[0].abs() > 0.99);

        // Reversal invariance: conjugating Gram by index reversal must match eigenvector to < 1e-12.
        let mut g1 = vec![4.0, 2.0, 0.0, 2.0, 3.0, 1.0, 0.0, 1.0, 2.0];
        let mut g2 = vec![2.0, 1.0, 0.0, 1.0, 3.0, 2.0, 0.0, 2.0, 4.0];
        let (_, u1) = power_iter_svd_vec(&mut g1, 3, &[]);
        let (_, u2) = power_iter_svd_vec(&mut g2, 3, &[]);
        let sgn = if u1[0] * u2[2] < 0.0 { -1.0 } else { 1.0 };
        for (&a, &b) in u1.iter().zip(u2.iter().rev()) {
            assert!((a - sgn * b).abs() < 1e-12);
        }
    }
}
