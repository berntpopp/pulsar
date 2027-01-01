//! Condensed bipartite `MEC`/Max-Cut haplotype solver, `ADAR` `A-to-I` / `APOBEC` `C-to-U`
//! linkage discriminator, read haplotagger, and `2x2` `ASJ`/`ASE` caller with BH-FDR.

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::config::LongReadPlatform;
use crate::phasing::phasing_error::{
    collect_snv_strand_counts, effective_platform, find_adar_clusters, is_bio_mod_motif,
    is_editing_base_pair, is_skewed_canonical_edit, singleton_passes_platform,
};
pub(crate) use crate::phasing::phasing_error::{
    reclassify_unphased_singleton, try_build_hom_alt_variant,
};
use crate::phasing::phasing_qual::{
    SiteQualCounts, apply_qual_orientation, build_kruskal_spanning_tree, connected_components,
    drna_reclassify_unphased_singleton, drna_singleton_passes,
};
use crate::phasing::{
    AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, PhaseSetSummary, PhasingConfig,
    ReadVarObs, VariantClass,
};
use crate::splicing::{HaplotypeTag, SpliceStrand};
use crate::stats::{apply_bh_and_classify, exact_binomial_two_sided_p, fisher_or_binomial_p};

pub(crate) type MecQualInputs<'a> = (
    &'a ReadVarObs,
    Option<&'a [Vec<u8>]>,
    Option<&'a [SiteQualCounts]>,
);

#[cfg_attr(not(test), allow(dead_code, reason = "used by unit tests"))]
pub(crate) fn solve_phase_sets_and_tag_reads(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
    variants: &mut [DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    cfg: &PhasingConfig,
) -> (Vec<PhaseSetSummary>, Vec<Option<(u32, HaplotypeTag)>>) {
    solve_phase_sets_and_tag_reads_with_quals(
        index,
        alignments,
        variants,
        (read_obs, None, None),
        cfg,
    )
}

pub(crate) fn solve_phase_sets_and_tag_reads_with_quals(
    index: &VariantSplicedIndex,
    alignments: &[Option<LongReadAlignment>],
    variants: &mut [DiscoveredRnaVariant],
    (read_obs, read_qbins, var_qcounts): MecQualInputs<'_>,
    cfg: &PhasingConfig,
) -> (Vec<PhaseSetSummary>, Vec<Option<(u32, HaplotypeTag)>>) {
    let num_reads = alignments.len();
    let sc = collect_snv_strand_counts(
        variants.len(),
        read_obs,
        alignments,
        effective_platform(cfg),
    );
    let edges = collect_pair_edges(read_obs, variants, false);
    let (mut adj, link) = build_linkage_adjacency(
        index.is_whole_genome(),
        variants.len(),
        &edges,
        variants,
        cfg,
    );
    if let Some(qb) = read_qbins {
        apply_qual_orientation(&mut adj, read_obs, qb, variants, false);
    }
    for comp in &connected_components(&adj) {
        if comp.len() >= 2 {
            solve_component_mec(comp, &adj, variants);
        }
    }
    classify_rna_editing(index, variants, &link, (&sc, var_qcounts), cfg);
    let het_comps = prune_non_het_edges_and_resolve(
        index,
        (read_obs, read_qbins),
        variants,
        (&sc, var_qcounts),
        cfg,
    );
    let read_tags = assign_reads_to_phase_sets(num_reads, variants, read_obs);
    let ps_counts = accumulate_ps_read_counts(variants, read_obs, &read_tags);
    let phase_sets = het_comps
        .iter()
        .filter(|c| c.len() >= 2)
        .filter_map(|c| summarize_component(c, variants, &ps_counts))
        .collect();
    (phase_sets, read_tags)
}

fn collect_pair_edges(
    read_obs: &ReadVarObs,
    variants: &[DiscoveredRnaVariant],
    het_only: bool,
) -> FxHashMap<(usize, usize), [u32; 4]> {
    let (mut edges, mut buf) = (FxHashMap::default(), Vec::new());
    let is_hc_het = |vi: usize| variants[vi].af >= 0.35 && variants[vi].gq >= 55;
    for obs in read_obs.iter().filter(|o| o.len() >= 2) {
        let slice = if het_only {
            buf.clear();
            buf.extend(
                obs.iter()
                    .copied()
                    .filter(|&(vi, _)| variants[vi].class == VariantClass::GermlineHet),
            );
            &buf[..]
        } else {
            obs.as_slice()
        };
        for i in 0..slice.len() {
            let win = (i + 1)..slice.len().min(i + 12);
            let far = slice
                .get(i + 12..)
                .unwrap_or(&[])
                .iter()
                .enumerate()
                .filter(|&(_, &(vi, _))| !het_only && is_hc_het(slice[i].0) && is_hc_het(vi))
                .take(2)
                .map(|(off, _)| i + 12 + off);
            for j in win.chain(far) {
                let ((u, au), (v, av)) = [(slice[j], slice[i]), (slice[i], slice[j])]
                    [usize::from(slice[i].0 <= slice[j].0)];
                if variants[u].chrom_id == variants[v].chrom_id
                    && variants[v].pos_0b.saturating_sub(variants[u].pos_0b) <= 100_000
                {
                    edges.entry((u, v)).or_insert([0u32; 4])
                        [(usize::from(au) << 1) | usize::from(av)] += 1;
                }
            }
        }
    }
    edges
}

fn prune_non_het_edges_and_resolve(
    index: &VariantSplicedIndex,
    (read_obs, read_qbins): (&ReadVarObs, Option<&[Vec<u8>]>),
    variants: &mut [DiscoveredRnaVariant],
    (strand_counts, var_qcounts): (&[[u32; 4]], Option<&[SiteQualCounts]>),
    cfg: &PhasingConfig,
) -> Vec<Vec<usize>> {
    let wg = index.is_whole_genome();
    let het_edges = collect_pair_edges(read_obs, variants, true);
    let (mut adj, _) = build_linkage_adjacency(wg, variants.len(), &het_edges, variants, cfg);
    if let Some(qb) = read_qbins {
        apply_qual_orientation(&mut adj, read_obs, qb, variants, true);
    }
    for v in variants.iter_mut() {
        (v.phase_set_1b, v.alt_on_hap1) = (None, false);
    }
    let anchor_gq = 30u8.max(cfg.min_gq);
    let het_comps = connected_components(&adj);
    for comp in &het_comps {
        let anchored = !wg
            || comp.iter().any(|&u| {
                variants[u].gq >= anchor_gq && var_qcounts.is_none_or(|vq| vq[u].alt_hiq() >= 2)
            });
        if comp.len() >= 2 && anchored {
            solve_component_mec(comp, &adj, variants);
        }
    }
    let adar_cl = var_qcounts.map(|_| find_adar_clusters(variants));
    for (idx, v) in variants.iter_mut().enumerate() {
        if let Some(vq) = var_qcounts {
            let is_cl = adar_cl.as_ref().is_some_and(|c| c[idx]);
            drna_reclassify_unphased_singleton(index, v, vq[idx], (wg, is_cl), cfg);
        } else {
            reclassify_unphased_singleton(index, v, wg, cfg, strand_counts.get(idx).copied());
        }
    }
    het_comps
}

struct LinkInfo {
    has_co_snp: Vec<bool>,
    has_disc_hc: Vec<bool>,
    best_minor_conc: Vec<u32>,
}

type LinkageGraph = (Vec<Vec<(usize, i32)>>, LinkInfo);

fn edge_linkage_stats(
    [n00, n01, n10, n11]: [u32; 4],
    min_edge_r2: f64,
) -> (f64, f64, i32, u32, bool) {
    let (tot, cis, trans) = (n00 + n01 + n10 + n11, n00 + n11, n01 + n10);
    let denom =
        f64::from(n10 + n11) * f64::from(n00 + n01) * f64::from(n01 + n11) * f64::from(n00 + n10);
    let d = f64::from(n11) * f64::from(n00) - f64::from(n10) * f64::from(n01);
    let r2 = if denom > 0.0 { (d * d) / denom } else { 0.0 };
    let disc = cis.min(trans);
    let minor_conc = if cis >= trans {
        n00.min(n11)
    } else {
        n01.min(n10)
    };
    // Retain standard r^2 >= min_edge_r2 edges plus ASE-skewed diploid edges where discordant
    // reads stay <= 10% of total AND strictly below the minor concordant count (>= 2, r^2 >= 0.35).
    let ase_skew_ok = r2 >= 0.35 && minor_conc >= 2 && disc < minor_conc && disc * 10 <= tot;
    let edge_ok = r2 >= min_edge_r2 || ase_skew_ok;
    (
        d,
        r2,
        cis.cast_signed() - trans.cast_signed(),
        minor_conc,
        edge_ok,
    )
}

/// The `r^2` a link needs: an A>G site needs the default even if `cfg` asks for less, as a few reads
/// link editing sites to real variants by chance, and a real variant in the phase set clears them all.
fn min_link_r2(u: &DiscoveredRnaVariant, v: &DiscoveredRnaVariant, cfg: &PhasingConfig) -> f64 {
    let may_be_edited = [u, v].iter().any(|v| is_editing_base_pair(v, true, true).0);
    let floor = [0.0, PhasingConfig::default().min_edge_r2][usize::from(may_be_edited)];
    cfg.min_edge_r2.max(floor)
}

fn build_linkage_adjacency(
    whole_genome: bool,
    m: usize,
    edges: &FxHashMap<(usize, usize), [u32; 4]>,
    variants: &mut [DiscoveredRnaVariant],
    cfg: &PhasingConfig,
) -> LinkageGraph {
    let mut adj = vec![Vec::new(); m];
    let mut best_r2 = vec![0.0_f64; m];
    let mut best_minor_conc = vec![0u32; m];
    let mut has_co_snp = vec![false; m];
    let mut has_disc_hc = vec![false; m];
    let is_hifi = effective_platform(cfg) == LongReadPlatform::Hifi;
    for (&(u, v), &counts) in edges {
        let [n00, n01, n10, n11] = counts;
        let tot = n00 + n01 + n10 + n11;
        if tot < 2 {
            continue;
        }
        (has_co_snp[u], has_co_snp[v]) = (true, true);
        let min_r2 = min_link_r2(&variants[u], &variants[v], cfg);
        let (d, r2, j_uv, minor_conc, disc_ok) = edge_linkage_stats(counts, min_r2);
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
        let ok_v = |v: &DiscoveredRnaVariant| {
            v.gq >= cfg.min_gq
                && (v.af >= 0.30
                    || (is_hifi && v.af >= 0.20)
                    || (v.af >= 0.25 && v.depth >= 25 && v.gq >= 55))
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

fn solve_component_mec(
    comp: &[usize],
    adj: &[Vec<(usize, i32)>],
    variants: &mut [DiscoveredRnaVariant],
) {
    let k = comp.len();
    let ps_1b = variants[comp[0]].pos_0b + 1;
    let local_adj: Vec<Vec<(usize, i32)>> = comp
        .iter()
        .map(|&u| {
            adj[u]
                .iter()
                .filter_map(|&(v, j)| comp.binary_search(&v).ok().map(|v_loc| (v_loc, j)))
                .collect()
        })
        .collect();
    let tree_adj = build_kruskal_spanning_tree(&local_adj);
    let (mut assigned, mut hap) = (vec![false; k], vec![false; k]);
    (assigned[0], hap[0]) = (true, true);
    let mut stack = vec![0usize];
    while let Some(u) = stack.pop() {
        for &(v, j_uv) in &tree_adj[u] {
            if !assigned[v] {
                assigned[v] = true;
                hap[v] = if j_uv >= 0 { hap[u] } else { !hap[u] };
                stack.push(v);
            }
        }
    }
    for _ in 0..8 {
        let mut improved = false;
        for u in 0..k {
            let score: i32 = local_adj[u]
                .iter()
                .map(|&(v, j)| if hap[u] == hap[v] { j } else { -j })
                .sum();
            if score < 0 {
                hap[u] = !hap[u];
                improved = true;
            }
        }
        if !improved {
            break;
        }
    }
    let flip = !hap[0];
    for (&u_glob, &h) in comp.iter().zip(&hap) {
        variants[u_glob].phase_set_1b = Some(ps_1b);
        variants[u_glob].alt_on_hap1 = h ^ flip;
    }
}

type PsTransSummary = (bool, u32, u16, bool, bool);

fn summarize_ps_transitions(
    variants: &[DiscoveredRnaVariant],
) -> FxHashMap<(u8, u32), PsTransSummary> {
    let mut ps_stats = FxHashMap::default();
    for v in variants {
        if v.class != VariantClass::GermlineHet {
            continue;
        }
        let Some(ps) = v.phase_set_1b else { continue };
        let pair = u16::from_le_bytes([v.ref_base, v.alt_base]);
        let is_tr = matches!(
            (v.ref_base, v.alt_base),
            (b'A', b'G') | (b'T', b'C') | (b'C', b'T') | (b'G', b'A')
        );
        let (is_atoi, is_ctou) = is_editing_base_pair(v, false, false);
        let non_edit = !is_tr
            || (v.strand != SpliceStrand::Unknown
                && v.alt_count >= 5
                && v.linkage_r2 >= 0.80
                && !is_atoi
                && !is_ctou);
        let is_adar_site = is_editing_base_pair(v, true, false).0;
        let entry = ps_stats
            .entry((v.chrom_id, ps))
            .or_insert((false, 0, pair, true, true));
        entry.0 |= non_edit;
        entry.1 += u32::from(v.alt_count >= 5 && v.linkage_r2 >= 0.80);
        entry.3 &= entry.2 == pair;
        entry.4 &= is_adar_site && entry.2 == pair;
    }
    ps_stats
}

fn classify_rna_editing(
    index: &VariantSplicedIndex,
    variants: &mut [DiscoveredRnaVariant],
    link: &LinkInfo,
    (strand_counts, var_qcounts): (&[[u32; 4]], Option<&[SiteQualCounts]>),
    cfg: &PhasingConfig,
) {
    let ps_stats = summarize_ps_transitions(variants);
    let adar_clusters = find_adar_clusters(variants);
    let plat = effective_platform(cfg);
    let wg = index.is_whole_genome();
    for (idx, v) in variants.iter_mut().enumerate() {
        if v.class != VariantClass::GermlineHet {
            continue;
        }
        let (has_tv, hc_cnt, _, same_tr_pair, all_same_adar) = v
            .phase_set_1b
            .and_then(|ps| ps_stats.get(&(v.chrom_id, ps)).copied())
            .unwrap_or((false, 0, 0, false, false));
        let hc_partners =
            hc_cnt.saturating_sub(u32::from(v.alt_count >= 5 && v.linkage_r2 >= 0.80));
        let has_gtf = index
            .chroms
            .get(usize::from(v.chrom_id))
            .is_some_and(|c| !c.annotated_donors.is_empty());
        let sc = strand_counts.get(idx).copied();
        let pass_sing = var_qcounts.map_or_else(
            || singleton_passes_platform(index, v, cfg, sc),
            |vq| drna_singleton_passes(index, v, vq[idx], cfg),
        );
        let hc_unphased = v.depth >= 25
            && v.alt_count >= 12
            && exact_binomial_two_sided_p(v.alt_count, v.depth) >= 0.60
            && v.gq >= 99;
        let weak_phase = link.has_co_snp[idx] && v.linkage_r2 < 0.45 && !hc_unphased;
        let low_af_unphased =
            v.phase_set_1b.is_none() && !pass_sing && (v.af < 0.35 || (wg && has_gtf));
        let disc_hc = v.depth >= 12 && link.has_disc_hc[idx] && (!hc_unphased || v.af < 0.50);
        let clean_2snp_tr =
            v.linkage_r2 >= 0.85 && link.best_minor_conc[idx] >= 3 && !all_same_adar;
        let weak_tr_ps = v.phase_set_1b.is_some()
            && !has_tv
            && !clean_2snp_tr
            && (hc_partners < 2 || v.linkage_r2 < 0.75);
        let is_motif =
            is_bio_mod_motif(index, v.chrom_id, v.pos_0b, (v.ref_base, v.alt_base), plat);
        let mod_motif = v.depth >= 12 && v.linkage_r2 < 0.70 && v.af < 0.40 && is_motif;
        let edit_sig = adar_clusters[idx] || is_skewed_canonical_edit(index, v);
        let any_strand = has_gtf
            && (v.strand == SpliceStrand::Unknown || wg)
            && (disc_hc
                || low_af_unphased
                || edit_sig
                || (weak_tr_ps && (hc_cnt == 0 || (same_tr_pair && v.gq < 30))));
        let (is_atoi, is_ctou) =
            is_editing_base_pair(v, weak_phase || weak_tr_ps || edit_sig, any_strand);
        let drna_guard = var_qcounts.is_none() || is_motif || edit_sig;
        let trigger =
            weak_phase || low_af_unphased || disc_hc || weak_tr_ps || mod_motif || edit_sig;
        if (is_atoi || is_ctou) && trigger && drna_guard {
            v.class = [VariantClass::RnaEditCtoU, VariantClass::RnaEditAtoI][usize::from(is_atoi)];
            (v.phase_set_1b, v.alt_on_hap1) = (None, false);
        }
    }
}

fn assign_reads_to_phase_sets(
    num_reads: usize,
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
) -> Vec<Option<(u32, HaplotypeTag)>> {
    let mut tags = vec![None; num_reads];
    let mut ps_votes: Vec<((bool, u32), i32, i32)> = Vec::new();
    for (r_idx, obs) in read_obs.iter().enumerate().take(num_reads) {
        if obs.is_empty() {
            continue;
        }
        ps_votes.clear();
        for &(v_idx, is_alt) in obs {
            let v = &variants[v_idx];
            if v.class != VariantClass::GermlineHet || v.gq == 0 {
                continue;
            }
            let (is_m, ps) = v.phase_set_1b.map_or((false, v.pos_0b + 1), |p| (true, p));
            let m_h1 = [is_alt, is_alt == v.alt_on_hap1][usize::from(is_m)];
            if let Some((_, h1, h2)) = ps_votes.iter_mut().find(|(k, _, _)| *k == (is_m, ps)) {
                (*h1, *h2) = (*h1 + i32::from(m_h1), *h2 + i32::from(!m_h1));
            } else {
                ps_votes.push(((is_m, ps), i32::from(m_h1), i32::from(!m_h1)));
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

pub(crate) fn prune_unlinked_read_tags(
    phase_sets: &[PhaseSetSummary],
    read_tags: &mut [Option<(u32, HaplotypeTag)>],
    alignments: &mut [Option<LongReadAlignment>],
) {
    for (tag, aln_opt) in read_tags.iter_mut().zip(alignments.iter_mut()) {
        if let Some((ps, htag)) = *tag {
            let valid = aln_opt.as_ref().is_some_and(|a| {
                phase_sets
                    .binary_search_by_key(&(a.chrom_id, ps), |s| (s.chrom_id, s.phase_set_1b))
                    .is_ok()
            });
            if !valid {
                *tag = None;
            } else if let Some(a) = aln_opt
                && a.haplotype == HaplotypeTag::Unknown
            {
                (a.haplotype, a.phase_set) = (htag, ps);
            }
        }
    }
}

fn accumulate_ps_read_counts(
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    read_tags: &[Option<(u32, HaplotypeTag)>],
) -> FxHashMap<(u8, u32), (u32, u32, u32)> {
    let mut counts: FxHashMap<(u8, u32), (u32, u32, u32)> = FxHashMap::default();
    for (obs, tag) in read_obs.iter().zip(read_tags.iter()) {
        let (Some((rps, htag)), Some(&(vi0, _))) = (*tag, obs.first()) else {
            continue;
        };
        let (cid, is_h1) = (variants[vi0].chrom_id, htag == HaplotypeTag::AltH1);
        let entry = counts.entry((cid, rps)).or_default();
        (entry.0, entry.1) = (entry.0 + u32::from(is_h1), entry.1 + u32::from(!is_h1));
        for &(v_idx, is_alt) in obs {
            let v = &variants[v_idx];
            if v.chrom_id == cid && v.phase_set_1b == Some(rps) {
                entry.2 += u32::from(is_h1 != (is_alt == v.alt_on_hap1));
            }
        }
    }
    counts
}

fn summarize_component(
    comp: &[usize],
    variants: &[DiscoveredRnaVariant],
    ps_counts: &FxHashMap<(u8, u32), (u32, u32, u32)>,
) -> Option<PhaseSetSummary> {
    let (first, last) = (&variants[*comp.first()?], &variants[*comp.last()?]);
    let (cid, ps_1b, end_pos_1b) = (first.chrom_id, first.phase_set_1b?, last.pos_0b + 1);
    let (h1_reads, h2_reads, mec_conflicts) =
        ps_counts.get(&(cid, ps_1b)).copied().unwrap_or_default();
    Some(PhaseSetSummary {
        chrom_id: cid,
        phase_set_1b: ps_1b,
        end_pos_1b,
        genomic_span_bp: end_pos_1b.saturating_sub(ps_1b) + 1,
        num_snps: comp.len(),
        h1_reads,
        h2_reads,
        mec_conflicts,
    })
}

/// `(chrom, phase set, donor, acceptor)` with its `(H1 reads, H2 reads, strand)`.
type JuncInc = ((u8, u32, u32, u32), (u32, u32, SpliceStrand));
type JuncIncMap = FxHashMap<(u8, u32, u32, u32), (u32, u32, SpliceStrand)>;
/// Phased reads of one `(chrom, phase set)` sorted by `start` with prefix-max `end` (`O(log R)` sweep).
type PsReadIndex<'a> = (Vec<(bool, &'a LongReadAlignment)>, Vec<u32>);
type PsReads<'a> = FxHashMap<(u8, u32), PsReadIndex<'a>>;

pub(crate) fn compute_asj_table(
    variants: &[DiscoveredRnaVariant],
    read_tags: &[Option<(u32, HaplotypeTag)>],
    alignments: &[Option<LongReadAlignment>],
) -> Vec<AlleleSpecificJunction> {
    let (junc_inc, ps_reads) = collect_phased_junction_counts(read_tags, alignments);
    let mut ps_pos: FxHashMap<(u8, u32), Vec<u32>> = FxHashMap::default();
    for v in variants {
        let ps = v.phase_set_1b.unwrap_or(v.pos_0b + 1);
        ps_pos.entry((v.chrom_id, ps)).or_default().push(v.pos_0b);
    }
    let to_row = |((cid, ps, d, a), (h1_inc, h2_inc, strand)): JuncInc| {
        if h1_inc + h2_inc < 2 {
            return None;
        }
        let (h1_exc, h2_exc) = ps_reads
            .get(&(cid, ps))
            .map_or((0, 0), |idx| count_exclusion_reads(idx, (d, a)));
        let psi_h1 = f64::from(h1_inc) / f64::from((h1_inc + h1_exc).max(1));
        let psi_h2 = f64::from(h2_inc) / f64::from((h2_inc + h2_exc).max(1));
        let p_value = fisher_or_binomial_p(h1_inc, h1_exc, h2_inc, h2_exc);
        let anchor_snp_1b = ps_pos.get(&(cid, ps)).map_or(ps, |p_list| {
            let i = p_list.partition_point(|&p| p < d);
            p_list[i.saturating_sub(1)..(i + 1).min(p_list.len())]
                .iter()
                .min_by_key(|&&p| p.abs_diff(d))
                .map_or(ps, |&p| p + 1)
        });
        if d.abs_diff(anchor_snp_1b.saturating_sub(1)) > 100_000 {
            return None;
        }
        Some(AlleleSpecificJunction {
            chrom_id: cid,
            donor_pos: d,
            acceptor_pos: a,
            strand,
            phase_set_1b: ps,
            anchor_snp_1b,
            h1_inc,
            h1_exc,
            h2_inc,
            h2_exc,
            psi_h1,
            psi_h2,
            delta_psi: psi_h1 - psi_h2,
            p_value,
            padj_fdr: p_value,
            classification: AsjClass::BiAllelic,
        })
    };
    let junctions: Vec<JuncInc> = junc_inc.into_iter().collect();
    let mut rows: Vec<_> = junctions.into_par_iter().filter_map(to_row).collect();
    rows.sort_by_key(|r| (r.chrom_id, r.donor_pos, r.acceptor_pos, r.phase_set_1b));
    apply_bh_and_classify(&mut rows);
    rows
}

fn collect_phased_junction_counts<'a>(
    read_tags: &[Option<(u32, HaplotypeTag)>],
    alignments: &'a [Option<LongReadAlignment>],
) -> (JuncIncMap, PsReads<'a>) {
    let (mut junc_inc, mut ps_reads) = (JuncIncMap::default(), PsReads::default());
    for (aln_opt, tag_opt) in alignments.iter().zip(read_tags.iter()) {
        let (Some(aln), Some((ps, htag))) = (aln_opt, *tag_opt) else {
            continue;
        };
        let is_h1 = htag == HaplotypeTag::AltH1;
        for j in &aln.junctions {
            let e = junc_inc
                .entry((aln.chrom_id, ps, j.donor_pos, j.acceptor_pos))
                .or_insert((0, 0, j.strand));
            (e.0, e.1) = (e.0 + u32::from(is_h1), e.1 + u32::from(!is_h1));
        }
        ps_reads
            .entry((aln.chrom_id, ps))
            .or_default()
            .0
            .push((is_h1, aln));
    }
    for (reads, max_end) in ps_reads.values_mut() {
        reads.sort_unstable_by_key(|r| (r.1.start, r.1.end));
        let mut mx = 0u32;
        max_end.extend(reads.iter().map(|&(_, a)| {
            mx = mx.max(a.end);
            mx
        }));
    }
    (junc_inc, ps_reads)
}
fn count_exclusion_reads((reads, max_end): &PsReadIndex<'_>, (d, a): (u32, u32)) -> (u32, u32) {
    let hi = reads.partition_point(|r| r.1.start < d);
    let lo = max_end[..hi].partition_point(|&me| me <= a);
    let (mut h1, mut h2) = (0u32, 0u32);
    for &(is_h1, aln) in &reads[lo..hi] {
        if excludes_junction(aln, (d, a)) {
            (h1, h2) = (h1 + u32::from(is_h1), h2 + u32::from(!is_h1));
        }
    }
    (h1, h2)
}
fn excludes_junction(aln: &LongReadAlignment, (d, a): (u32, u32)) -> bool {
    if aln.start >= d || aln.end <= a {
        return false;
    }
    let introns = &aln.junctions;
    let at_d = introns
        .partition_point(|j| j.donor_pos <= d)
        .checked_sub(1)
        .map(|i| (introns[i].donor_pos, introns[i].acceptor_pos));
    if at_d == Some((d, a)) {
        return false;
    }
    let exon_from = |n: usize| n.checked_sub(1).map(|i| aln.spans[i].end);
    exon_from(aln.spans.partition_point(|s| s.start <= d)).is_some_and(|end| end > d)
        || exon_from(aln.spans.partition_point(|s| s.start < a)).is_some_and(|end| end >= a)
        || at_d.is_some_and(|(jd, ja)| jd == d || ja >= a)
        || introns.binary_search_by_key(&a, |j| j.acceptor_pos).is_ok()
}

#[cfg(test)]
#[path = "phasing_mec_tests.rs"]
mod tests;
