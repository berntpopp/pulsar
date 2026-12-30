//! Empirical 2-bit QUAL-weighted MEC pair-edge construction and read haplotag voting for
//! `ont-drna` (`#420`, Wave 3 `P3.2`).

use rustc_hash::FxHashMap;

use crate::config::LongReadPlatform;
use crate::phasing::phasing_error::effective_platform;
use crate::phasing::phasing_qual::{DEFAULT_Q_BIN, ReadQualBins};
use crate::phasing::{DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass};
use crate::phasing_mec::{LinkGraph, LinkInfo};
use crate::splicing::HaplotypeTag;

/// Precomputed integer log-odds weights `round(10 * ln((1 - p) / p))` for a pair of observations
/// with 2-bit bins `(q_u, q_v)`, derived from the frozen Wave 0 `P0.6` HG002 mismatch rates
/// `[0.1144, 0.0302, 0.0106, 0.0037]` where `p = e_u(1 - e_v) + (1 - e_u)e_v`.
pub(crate) const PAIR_WEIGHTS: [[u32; 4]; 4] = [
    [14, 18, 20, 20],
    [18, 28, 32, 34],
    [20, 32, 38, 42],
    [20, 34, 42, 49],
];

/// Precomputed integer log-odds weights `round(10 * ln((1 - e) / e))` per observation bin
/// (`0: Q<10`, `1: Q10-14`, `2: Q15-19`, `3: Q>=20`) for read-to-haplotype voting.
pub(crate) const OBS_WEIGHTS: [i32; 4] = [20, 35, 45, 56];

/// Pairwise SNP linkage counts: both raw physical read counts and QUAL-weighted log-odds totals.
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub(crate) struct WeightedPairEdge {
    pub(crate) raw: [u32; 4],
    pub(crate) weighted: [u32; 4],
}

#[inline]
pub(crate) const fn pair_weight(q_u: u8, q_v: u8) -> u32 {
    PAIR_WEIGHTS[(q_u & 3) as usize][(q_v & 3) as usize]
}

#[inline]
pub(crate) const fn obs_weight(q_bin: u8) -> i32 {
    OBS_WEIGHTS[(q_bin & 3) as usize]
}

type WeightedEdgeMap = FxHashMap<(usize, usize), WeightedPairEdge>;

/// Collect pairwise SNP edges weighted by [`PAIR_WEIGHTS`] alongside raw read counts.
pub(crate) fn collect_pair_edges_weighted(
    read_obs: &ReadVarObs,
    read_qbins: &ReadQualBins,
    variants: &[DiscoveredRnaVariant],
    het_only: bool,
) -> WeightedEdgeMap {
    let mut edges = WeightedEdgeMap::default();
    let mut buf: Vec<(usize, bool, u8)> = Vec::new();
    let is_hc_het = |vi: usize| variants[vi].af >= 0.35 && variants[vi].gq >= 55;
    for (r_idx, obs) in read_obs.iter().enumerate() {
        if obs.len() < 2 {
            continue;
        }
        let qbins = read_qbins.get(r_idx).map_or(&[][..], Vec::as_slice);
        buf.clear();
        for (k, &(vi, alt)) in obs.iter().enumerate() {
            if !het_only || variants[vi].class == VariantClass::GermlineHet {
                let qb = qbins.get(k).copied().unwrap_or(DEFAULT_Q_BIN);
                buf.push((vi, alt, qb));
            }
        }
        for i in 0..buf.len() {
            let win = (i + 1)..buf.len().min(i + 12);
            let far = buf
                .get(i + 12..)
                .unwrap_or(&[])
                .iter()
                .enumerate()
                .filter(|&(_, &(vi, _, _))| !het_only && is_hc_het(buf[i].0) && is_hc_het(vi))
                .take(2)
                .map(|(off, _)| i + 12 + off);
            for j in win.chain(far) {
                let ((u, au, qu), (v, av, qv)) =
                    [(buf[j], buf[i]), (buf[i], buf[j])][usize::from(buf[i].0 <= buf[j].0)];
                if variants[u].chrom_id == variants[v].chrom_id
                    && variants[v].pos_0b.saturating_sub(variants[u].pos_0b) <= 100_000
                {
                    let slot = (usize::from(au) << 1) | usize::from(av);
                    let e = edges.entry((u, v)).or_default();
                    e.raw[slot] = e.raw[slot].saturating_add(1);
                    e.weighted[slot] = e.weighted[slot].saturating_add(pair_weight(qu, qv));
                }
            }
        }
    }
    edges
}

/// Compute weighted linkage statistics `(d, r2, j_uv, raw_minor_conc, edge_ok)` for a pair edge.
pub(crate) fn weighted_edge_linkage_stats(
    edge: WeightedPairEdge,
    min_edge_r2: f64,
) -> (f64, f64, i32, u32, bool) {
    let [w00, w01, w10, w11] = edge.weighted;
    let (w_tot, w_cis, w_trans) = (
        w00.saturating_add(w01)
            .saturating_add(w10)
            .saturating_add(w11),
        w00.saturating_add(w11),
        w01.saturating_add(w10),
    );
    let (f00, f01, f10, f11) = (
        f64::from(w00),
        f64::from(w01),
        f64::from(w10),
        f64::from(w11),
    );
    let denom = (f10 + f11) * (f00 + f01) * (f01 + f11) * (f00 + f10);
    let d = f11 * f00 - f10 * f01;
    let r2 = if denom > 0.0 { (d * d) / denom } else { 0.0 };
    let w_disc = w_cis.min(w_trans);
    let w_minor = if w_cis >= w_trans {
        w00.min(w11)
    } else {
        w01.min(w10)
    };
    let [n00, n01, n10, n11] = edge.raw;
    let raw_minor = if w_cis >= w_trans {
        n00.min(n11)
    } else {
        n01.min(n10)
    };
    let ase_skew_ok = r2 >= 0.35
        && raw_minor >= 2
        && w_disc < w_minor
        && u64::from(w_disc) * 10 <= u64::from(w_tot);
    let edge_ok = r2 >= min_edge_r2 || ase_skew_ok;
    let j_uv = i32::try_from(w_cis)
        .unwrap_or(i32::MAX >> 1)
        .saturating_sub(i32::try_from(w_trans).unwrap_or(i32::MAX >> 1));
    (d, r2, j_uv, raw_minor, edge_ok)
}

/// Collect QUAL-weighted pair edges and build the linkage adjacency graph for `ont-drna`.
pub(crate) fn build_weighted_graph(
    whole_genome: bool,
    variants: &mut [DiscoveredRnaVariant],
    (read_obs, read_qbins): (&ReadVarObs, &ReadQualBins),
    het_only: bool,
    cfg: &PhasingConfig,
) -> LinkGraph {
    let edges = collect_pair_edges_weighted(read_obs, read_qbins, variants, het_only);
    build_linkage_adjacency_weighted(whole_genome, variants.len(), &edges, variants, cfg)
}

/// Build the QUAL-weighted linkage graph for MEC phasing on `ont-drna`.
pub(crate) fn build_linkage_adjacency_weighted(
    whole_genome: bool,
    m: usize,
    edges: &FxHashMap<(usize, usize), WeightedPairEdge>,
    variants: &mut [DiscoveredRnaVariant],
    cfg: &PhasingConfig,
) -> LinkGraph {
    let mut adj = vec![Vec::new(); m];
    let mut best_r2 = vec![0.0_f64; m];
    let mut best_minor_conc = vec![0u32; m];
    let mut has_co_snp = vec![false; m];
    let mut has_disc_hc = vec![false; m];
    let is_hifi = effective_platform(cfg) == LongReadPlatform::Hifi;
    for (&(u, v), &edge) in edges {
        let [n00, n01, n10, n11] = edge.raw;
        let tot = n00 + n01 + n10 + n11;
        if tot < 2 {
            continue;
        }
        has_co_snp[u] = true;
        has_co_snp[v] = true;
        let (d, r2, j_uv, minor_conc, disc_ok) = weighted_edge_linkage_stats(edge, cfg.min_edge_r2);
        let mid_disc = variants[u].depth >= 12
            && variants[v].depth >= 12
            && variants[u].gq < 95
            && variants[v].gq < 95
            && tot >= 4
            && r2 < 0.40;
        let hi_disc = variants[u].depth >= 25
            && variants[v].depth >= 25
            && variants[v].pos_0b.saturating_sub(variants[u].pos_0b) <= 250
            && tot >= 15
            && !disc_ok;
        has_disc_hc[u] |= mid_disc || (hi_disc && variants[u].af < 0.50);
        has_disc_hc[v] |= mid_disc || (hi_disc && variants[v].af < 0.50);
        let ok_v = |var: &DiscoveredRnaVariant| {
            var.gq >= cfg.min_gq
                && (var.af >= 0.30
                    || (is_hifi && var.af >= 0.20)
                    || (var.af >= 0.25 && var.depth >= 25 && var.gq >= 55))
        };
        let valid_pair = ok_v(&variants[u]) && ok_v(&variants[v]);
        let bi_hap =
            valid_pair && ((d > 0.0 && n11 >= 1 && n00 >= 1) || (d < 0.0 && n10 >= 1 && n01 >= 1));
        let strong_hap = (d > 0.0 && n11 >= 2 && n00 >= 2) || (d < 0.0 && n10 >= 2 && n01 >= 2);
        let u_ok = variants[u].depth < 12 || strong_hap;
        let v_ok = variants[v].depth < 12 || strong_hap;
        if disc_ok && bi_hap && (!whole_genome || (u_ok && v_ok)) {
            best_r2[u] = best_r2[u].max(if u_ok { r2 } else { 0.0 });
            best_r2[v] = best_r2[v].max(if v_ok { r2 } else { 0.0 });
            best_minor_conc[u] = best_minor_conc[u].max(minor_conc);
            best_minor_conc[v] = best_minor_conc[v].max(minor_conc);
            adj[u].push((v, j_uv));
            adj[v].push((u, j_uv));
        }
    }
    for (v, r2) in variants.iter_mut().zip(best_r2) {
        v.linkage_r2 = r2;
    }
    (
        adj,
        LinkInfo {
            has_co_snp,
            has_disc_hc,
            best_minor_conc,
        },
    )
}

/// Assign each read to a phase set and haplotype (unweighted for non-`ont-drna`, QUAL-weighted
/// when `read_qbins` is `Some` on `ont-drna`).
pub(crate) fn assign_reads_to_phase_sets(
    num_reads: usize,
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    read_qbins: Option<&ReadQualBins>,
) -> Vec<Option<(u32, HaplotypeTag)>> {
    let mut tags = vec![None; num_reads];
    let mut ps_votes: Vec<((bool, u32), i32, i32)> = Vec::new();
    for (r_idx, obs) in read_obs.iter().enumerate().take(num_reads) {
        if obs.is_empty() {
            continue;
        }
        let qbins = read_qbins.and_then(|q| q.get(r_idx)).map(Vec::as_slice);
        ps_votes.clear();
        for (k, &(v_idx, is_alt)) in obs.iter().enumerate() {
            let v = &variants[v_idx];
            if v.class != VariantClass::GermlineHet || v.gq == 0 {
                continue;
            }
            let w = qbins.map_or(1, |qb| {
                obs_weight(qb.get(k).copied().unwrap_or(DEFAULT_Q_BIN))
            });
            let (is_m, ps) = v.phase_set_1b.map_or((false, v.pos_0b + 1), |p| (true, p));
            let m_h1 = [is_alt, is_alt == v.alt_on_hap1][usize::from(is_m)];
            let (dh1, dh2) = if m_h1 { (w, 0) } else { (0, w) };
            if let Some((_, h1, h2)) = ps_votes.iter_mut().find(|(key, _, _)| *key == (is_m, ps)) {
                (*h1, *h2) = (h1.saturating_add(dh1), h2.saturating_add(dh2));
            } else {
                ps_votes.push(((is_m, ps), dh1, dh2));
            }
        }
        let best = ps_votes
            .iter()
            .copied()
            .filter(|&(_, h1, h2)| h1 != h2)
            .max_by_key(|&((is_multi, ps), h1, h2)| {
                (is_multi, (h1 - h2).abs(), h1 + h2, u32::MAX - ps)
            });
        if let Some(((_, ps), h1_votes, h2_votes)) = best {
            let htag = [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from(h1_votes > h2_votes)];
            tags[r_idx] = Some((ps, htag));
        }
    }
    tags
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::SpliceStrand;

    fn make_het(pos: u32) -> DiscoveredRnaVariant {
        DiscoveredRnaVariant {
            chrom_id: 0,
            pos_0b: pos,
            ref_base: b'A',
            alt_base: b'G',
            ref_count: 5,
            alt_count: 5,
            depth: 10,
            af: 0.5,
            gq: 40,
            strand: SpliceStrand::Forward,
            class: VariantClass::GermlineHet,
            phase_set_1b: Some(101),
            alt_on_hap1: true,
            linkage_r2: 1.0,
        }
    }

    #[test]
    fn pair_weights_are_monotone_and_high_q_beats_low_q_discordance() {
        assert!(pair_weight(0, 0) < pair_weight(1, 1));
        assert!(pair_weight(1, 1) < pair_weight(2, 2));
        assert!(pair_weight(2, 2) < pair_weight(3, 3));

        // 2 high-Q cis reads (Q>=20, weight 49 each) vs 2 low-Q trans reads (Q<10, weight 14 each):
        // unweighted would be tied (j_uv == 0), weighted strongly favors cis (j_uv == +70).
        let vars = vec![make_het(100), make_het(200)];
        let obs = vec![
            vec![(0, false), (1, false)],
            vec![(0, true), (1, true)],
            vec![(0, false), (1, true)],
            vec![(0, true), (1, false)],
        ];
        let qbins = vec![vec![3, 3], vec![3, 3], vec![0, 0], vec![0, 0]];
        let edges = collect_pair_edges_weighted(&obs, &qbins, &vars, true);
        let edge = edges[&(0, 1)];
        assert_eq!(edge.raw, [1, 1, 1, 1]);
        let (_, r2, j_uv, _, _) = weighted_edge_linkage_stats(edge, 0.65);
        assert_eq!(j_uv, 2 * 49 - 2 * 14);
        assert!(
            r2 > 0.30,
            "weighted r2 should reflect high-Q cis dominance: {r2}"
        );

        // Read with 1 high-Q H1 observation and 1 low-Q H2 error gets assigned H1.
        let r_obs = vec![vec![(0, true), (1, false)]];
        let r_q = vec![vec![3, 0]];
        let tags = assign_reads_to_phase_sets(1, &vars, &r_obs, Some(&r_q));
        assert_eq!(tags[0], Some((101, HaplotypeTag::AltH1)));
    }
}
