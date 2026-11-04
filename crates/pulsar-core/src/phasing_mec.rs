//! Condensed bipartite `MEC`/Max-Cut haplotype solver, `ADAR` `A-to-I` / `APOBEC` `C-to-U`
//! linkage discriminator, read haplotagger, and `2x2` `ASJ`/`ASE` caller with BH-FDR.

use rustc_hash::FxHashMap;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::phasing::{
    AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, PhaseSetSummary, ReadVarObs,
    VariantClass,
};
use crate::phasing_indel::{exact_binomial_two_sided_p, ln_choose};
use crate::splicing::{HaplotypeTag, SpliceStrand, benjamini_hochberg_fdr};

pub(crate) fn try_build_hom_alt_variant(
    index: &VariantSplicedIndex,
    (cid, pos, ref_b, alt_b): (u8, u32, u8, u8),
    (ref_cnt, alt_cnt): (u32, u32),
    strand: SpliceStrand,
) -> Option<DiscoveredRnaVariant> {
    let dp = ref_cnt + alt_cnt;
    if dp < 18
        || ref_cnt > 0
        || strand == SpliceStrand::Unknown
        || is_rna_mod_motif(index, cid, pos)
    {
        return None;
    }
    Some(DiscoveredRnaVariant {
        chrom_id: cid,
        pos_0b: pos,
        ref_base: ref_b,
        alt_base: alt_b,
        ref_count: ref_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af: 1.0,
        gq: compute_hom_alt_gq(ref_cnt, alt_cnt),
        strand,
        class: VariantClass::GermlineHomAlt,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    })
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
fn compute_hom_alt_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let (r, k, eps) = (f64::from(ref_cnt), f64::from(alt_cnt), 0.015_f64);
    let ll_hom_alt = k * (1.0 - eps).ln() + r * eps.ln();
    let ll_het = (k + r) * 0.5_f64.ln();
    let ll_hom_ref = k * eps.ln() + r * (1.0 - eps).ln();
    (((ll_hom_alt - ll_het.max(ll_hom_ref)).max(0.0) * 4.342_944_8)
        .round()
        .min(99.0)) as u8
}

pub(crate) fn solve_phase_sets_and_tag_reads(
    index: &VariantSplicedIndex,
    num_reads: usize,
    variants: &mut [DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    alignments: &mut [Option<LongReadAlignment>],
) -> (Vec<PhaseSetSummary>, Vec<Option<(u32, HaplotypeTag)>>) {
    let m = variants.len();
    let mut edges: FxHashMap<(usize, usize), [u32; 4]> = FxHashMap::default();
    for obs in read_obs.iter().filter(|o| o.len() >= 2) {
        for i in 0..obs.len() {
            for j in (i + 1)..obs.len().min(i + 12) {
                let ((u, au), (v, av)) = if obs[i].0 <= obs[j].0 {
                    (obs[i], obs[j])
                } else {
                    (obs[j], obs[i])
                };
                if variants[u].chrom_id == variants[v].chrom_id
                    && variants[v].pos_0b.saturating_sub(variants[u].pos_0b) <= 100_000
                {
                    let cell = (usize::from(au) << 1) | usize::from(av);
                    edges.entry((u, v)).or_default()[cell] += 1;
                }
            }
        }
    }
    let whole_genome = index.is_whole_genome();
    let (mut adj, has_co_snp, has_disc_hc) =
        build_linkage_adjacency(whole_genome, m, &edges, variants);
    for comp in &connected_components(&adj) {
        if comp.len() >= 2 {
            solve_component_mec(comp, &adj, variants);
        }
    }
    classify_rna_editing(index, variants, &has_co_snp, &has_disc_hc);
    let het_comps = prune_non_het_edges_and_resolve(whole_genome, &mut adj, variants);
    let read_tags = assign_reads_to_phase_sets(num_reads, variants, read_obs, alignments);
    let phase_sets = het_comps
        .iter()
        .filter(|c| c.len() >= 2)
        .filter_map(|c| summarize_component(c, variants, read_obs, &read_tags))
        .collect();
    (phase_sets, read_tags)
}

fn prune_non_het_edges_and_resolve(
    whole_genome: bool,
    adj: &mut [Vec<(usize, i32)>],
    variants: &mut [DiscoveredRnaVariant],
) -> Vec<Vec<usize>> {
    for (u, neighbors) in adj.iter_mut().enumerate() {
        neighbors.retain(|&(v, _)| {
            variants[u].class == VariantClass::GermlineHet
                && variants[v].class == VariantClass::GermlineHet
        });
    }
    for v in variants.iter_mut() {
        (v.phase_set_1b, v.alt_on_hap1) = (None, false);
    }
    let het_comps = connected_components(adj);
    for comp in &het_comps {
        if comp.len() >= 2 && (!whole_genome || comp.iter().any(|&u| variants[u].gq >= 55)) {
            solve_component_mec(comp, adj, variants);
        }
    }
    for v in variants.iter_mut() {
        reclassify_unphased_singleton(v, whole_genome);
    }
    het_comps
}

fn reclassify_unphased_singleton(v: &mut DiscoveredRnaVariant, whole_genome: bool) {
    let binom_ok = exact_binomial_two_sided_p(v.alt_count, v.depth) >= 0.60;
    let hc = v.depth >= 38 && v.alt_count >= 12 && binom_ok && v.gq >= 99;
    if v.class != VariantClass::GermlineHet
        || v.phase_set_1b.is_some()
        || (!whole_genome && v.af >= 0.35)
        || (whole_genome && hc && (v.ref_base, v.alt_base) != (b'A', b'T'))
    {
        return;
    }
    let any_strand = whole_genome && v.strand == SpliceStrand::Unknown;
    let (is_atoi, is_ctou) = is_editing_base_pair(v, whole_genome, any_strand);
    if is_atoi || is_ctou {
        v.class = [VariantClass::RnaEditCtoU, VariantClass::RnaEditAtoI][usize::from(is_atoi)];
    } else if whole_genome {
        v.gq = 0;
    }
}

type LinkageGraph = (Vec<Vec<(usize, i32)>>, Vec<bool>, Vec<bool>);

fn build_linkage_adjacency(
    whole_genome: bool,
    m: usize,
    edges: &FxHashMap<(usize, usize), [u32; 4]>,
    variants: &mut [DiscoveredRnaVariant],
) -> LinkageGraph {
    let mut adj = vec![Vec::new(); m];
    let mut best_r2 = vec![0.0_f64; m];
    let mut has_co_snp = vec![false; m];
    let mut has_disc_hc = vec![false; m];
    for (&(u, v), &[n00, n01, n10, n11]) in edges {
        let tot = n00 + n01 + n10 + n11;
        if tot < 2 {
            continue;
        }
        has_co_snp[u] = true;
        has_co_snp[v] = true;
        let (r1, r0) = (f64::from(n10 + n11), f64::from(n00 + n01));
        let (c1, c0) = (f64::from(n01 + n11), f64::from(n00 + n10));
        let denom = r1 * r0 * c1 * c0;
        let d = f64::from(n11) * f64::from(n00) - f64::from(n10) * f64::from(n01);
        let r2 = if denom > 0.0 { (d * d) / denom } else { 0.0 };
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
            && r2 < 0.65;
        has_disc_hc[u] |= mid_disc || (hi_disc && variants[u].af < 0.50);
        has_disc_hc[v] |= mid_disc || (hi_disc && variants[v].af < 0.50);
        let valid_pair = variants[u].gq >= 20
            && variants[u].af >= 0.30
            && variants[v].gq >= 20
            && variants[v].af >= 0.30;
        let bi_hap =
            valid_pair && ((d > 0.0 && n11 >= 1 && n00 >= 1) || (d < 0.0 && n10 >= 1 && n01 >= 1));
        let strong_hap = (d > 0.0 && n11 >= 2 && n00 >= 2) || (d < 0.0 && n10 >= 2 && n01 >= 2);
        let u_ok = variants[u].depth < 12 || strong_hap;
        let v_ok = variants[v].depth < 12 || strong_hap;
        if r2 >= 0.65 && bi_hap && (!whole_genome || (u_ok && v_ok)) {
            best_r2[u] = best_r2[u].max(if u_ok { r2 } else { 0.0 });
            best_r2[v] = best_r2[v].max(if v_ok { r2 } else { 0.0 });
            let j_uv = (n00 + n11).cast_signed() - (n10 + n01).cast_signed();
            adj[u].push((v, j_uv));
            adj[v].push((u, j_uv));
        }
    }
    for (v, r2) in variants.iter_mut().zip(best_r2) {
        v.linkage_r2 = r2;
    }
    (adj, has_co_snp, has_disc_hc)
}

fn connected_components(adj: &[Vec<(usize, i32)>]) -> Vec<Vec<usize>> {
    let mut visited = vec![false; adj.len()];
    let mut comps = Vec::new();
    for start in 0..adj.len() {
        if !visited[start] && !adj[start].is_empty() {
            let (mut comp, mut queue) = (Vec::new(), vec![start]);
            visited[start] = true;
            while let Some(u) = queue.pop() {
                comp.push(u);
                for &(v, _) in &adj[u] {
                    if !std::mem::replace(&mut visited[v], true) {
                        queue.push(v);
                    }
                }
            }
            comp.sort_unstable();
            comps.push(comp);
        }
    }
    comps
}

fn build_kruskal_spanning_tree(local_adj: &[Vec<(usize, i32)>]) -> Vec<Vec<(usize, i32)>> {
    let k = local_adj.len();
    let mut cand_edges = Vec::new();
    for (u, nbrs) in local_adj.iter().enumerate() {
        for &(v, j_uv) in nbrs {
            if u < v {
                cand_edges.push((u, v, j_uv));
            }
        }
    }
    cand_edges.sort_by(|a, b| {
        b.2.unsigned_abs()
            .cmp(&a.2.unsigned_abs())
            .then_with(|| (a.0, a.1).cmp(&(b.0, b.1)))
    });
    let mut parent: Vec<usize> = (0..k).collect();
    let find_root = |parent: &mut [usize], mut x: usize| {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };
    let mut tree_adj = vec![Vec::new(); k];
    for (u, v, j_uv) in cand_edges {
        let (ru, rv) = (find_root(&mut parent, u), find_root(&mut parent, v));
        if ru != rv {
            parent[rv] = ru;
            tree_adj[u].push((v, j_uv));
            tree_adj[v].push((u, j_uv));
        }
    }
    tree_adj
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

fn summarize_ps_transitions(
    variants: &[DiscoveredRnaVariant],
) -> FxHashMap<(u8, u32), (bool, u32, u16, bool)> {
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
        let entry = ps_stats
            .entry((v.chrom_id, ps))
            .or_insert((false, 0, pair, true));
        entry.0 |= !is_tr;
        entry.1 += u32::from(v.alt_count >= 5 && v.linkage_r2 >= 0.80);
        entry.3 &= entry.2 == pair;
    }
    ps_stats
}

fn is_editing_base_pair(v: &DiscoveredRnaVariant, unk_ok: bool, any_strand: bool) -> (bool, bool) {
    let f_ok = any_strand
        || v.strand == SpliceStrand::Forward
        || (v.strand == SpliceStrand::Unknown && unk_ok);
    let r_ok = any_strand || v.strand == SpliceStrand::Reverse;
    let is_atoi = (v.ref_base == b'A' && v.alt_base == b'G' && f_ok)
        || (v.ref_base == b'T' && v.alt_base == b'C' && r_ok);
    let is_ctou = (v.ref_base == b'C' && v.alt_base == b'T' && f_ok)
        || (v.ref_base == b'G' && v.alt_base == b'A' && r_ok);
    (is_atoi, is_ctou)
}

fn classify_rna_editing(
    index: &VariantSplicedIndex,
    variants: &mut [DiscoveredRnaVariant],
    has_co_snp: &[bool],
    has_disc_hc: &[bool],
) {
    let ps_stats = summarize_ps_transitions(variants);
    for (idx, v) in variants.iter_mut().enumerate() {
        if v.class != VariantClass::GermlineHet {
            continue;
        }
        let (has_tv, hc_cnt, _, same_tr_pair) = v
            .phase_set_1b
            .and_then(|ps| ps_stats.get(&(v.chrom_id, ps)).copied())
            .unwrap_or((false, 0, 0, false));
        let hc_partners =
            hc_cnt.saturating_sub(u32::from(v.alt_count >= 5 && v.linkage_r2 >= 0.80));
        let has_gtf = index
            .chroms
            .get(usize::from(v.chrom_id))
            .is_some_and(|c| !c.annotated_donors.is_empty());
        let hc_unphased = v.depth >= 25
            && v.alt_count >= 12
            && exact_binomial_two_sided_p(v.alt_count, v.depth) >= 0.60
            && v.gq >= 99;
        let weak_phase = has_co_snp[idx] && v.linkage_r2 < 0.45 && !hc_unphased;
        let low_af_unphased = v.phase_set_1b.is_none()
            && (v.af < 0.35 || (index.is_whole_genome() && has_gtf && !hc_unphased));
        let disc_hc = v.depth >= 12 && has_disc_hc[idx] && (!hc_unphased || v.af < 0.50);
        let weak_tr_ps =
            v.phase_set_1b.is_some() && !has_tv && (hc_partners < 2 || v.linkage_r2 < 0.75);
        let mod_motif = v.depth >= 12
            && v.linkage_r2 < 0.70
            && v.af < 0.40
            && is_rna_mod_motif(index, v.chrom_id, v.pos_0b);
        let any_strand = has_gtf
            && (v.strand == SpliceStrand::Unknown || index.is_whole_genome())
            && (disc_hc
                || low_af_unphased
                || (weak_tr_ps && (hc_cnt == 0 || (same_tr_pair && v.gq < 30))));
        let (is_atoi, is_ctou) = is_editing_base_pair(v, weak_phase || weak_tr_ps, any_strand);
        if (is_atoi || is_ctou)
            && (weak_phase || low_af_unphased || disc_hc || weak_tr_ps || mod_motif)
        {
            v.class = [VariantClass::RnaEditCtoU, VariantClass::RnaEditAtoI][usize::from(is_atoi)];
            (v.phase_set_1b, v.alt_on_hap1) = (None, false);
        }
    }
}

fn is_rna_mod_motif(index: &VariantSplicedIndex, cid: u8, pos: u32) -> bool {
    let p = pos as usize;
    let Some(w) = index
        .chroms
        .get(cid as usize)
        .and_then(|c| c.ref_seq.get(p.checked_sub(2)?..=p + 2))
    else {
        return false;
    };
    let has_dinuc = w.windows(2).any(|d| {
        d.eq_ignore_ascii_case(b"AC")
            || d.eq_ignore_ascii_case(b"GT")
            || d.eq_ignore_ascii_case(b"CG")
    });
    let pyr = w
        .iter()
        .filter(|b| matches!(b.to_ascii_uppercase(), b'C' | b'T'))
        .count();
    has_dinuc || !(2..=3).contains(&pyr)
}

fn assign_reads_to_phase_sets(
    num_reads: usize,
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    alignments: &mut [Option<LongReadAlignment>],
) -> Vec<Option<(u32, HaplotypeTag)>> {
    let mut tags = vec![None; num_reads];
    let mut ps_votes: Vec<((bool, u32), i32, i32)> = Vec::new();
    for r_idx in 0..num_reads {
        let obs = &read_obs[r_idx];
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
            let m_h1 = if is_m {
                is_alt == v.alt_on_hap1
            } else {
                is_alt
            };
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
            if let Some(aln) = &mut alignments[r_idx]
                && aln.haplotype == HaplotypeTag::Unknown
            {
                aln.haplotype = htag;
            }
        }
    }
    tags
}

fn summarize_component(
    comp: &[usize],
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    read_tags: &[Option<(u32, HaplotypeTag)>],
) -> Option<PhaseSetSummary> {
    let first = &variants[*comp.first()?];
    let last = &variants[*comp.last()?];
    let ps_1b = first.phase_set_1b?;
    let end_1b = last.pos_0b + 1;
    let (mut h1_reads, mut h2_reads, mut mec) = (0u32, 0u32, 0u32);
    for (obs, tag) in read_obs.iter().zip(read_tags.iter()) {
        let Some((rps, htag)) = *tag else { continue };
        if rps != ps_1b
            || !obs
                .iter()
                .any(|&(vi, _)| variants[vi].chrom_id == first.chrom_id)
        {
            continue;
        }
        (h1_reads, h2_reads) = (
            h1_reads + u32::from(htag == HaplotypeTag::AltH1),
            h2_reads + u32::from(htag != HaplotypeTag::AltH1),
        );
        for &(v_idx, is_alt) in obs {
            let v = &variants[v_idx];
            if v.chrom_id == first.chrom_id && v.phase_set_1b == Some(ps_1b) {
                mec += u32::from((htag == HaplotypeTag::AltH1) != (is_alt == v.alt_on_hap1));
            }
        }
    }
    Some(PhaseSetSummary {
        chrom_id: first.chrom_id,
        phase_set_1b: ps_1b,
        end_pos_1b: end_1b,
        genomic_span_bp: end_1b.saturating_sub(ps_1b) + 1,
        num_snps: comp.len(),
        h1_reads,
        h2_reads,
        mec_conflicts: mec,
    })
}

type JuncIncMap = FxHashMap<(u8, u32, u32, u32), (u32, u32, SpliceStrand)>;
type PhasedReadSpan = (HaplotypeTag, u32, u32, Vec<(u32, u32)>);
type PsReadSpanMap = FxHashMap<(u8, u32), Vec<PhasedReadSpan>>;

pub(crate) fn compute_asj_table(
    variants: &[DiscoveredRnaVariant],
    read_tags: &[Option<(u32, HaplotypeTag)>],
    alignments: &[Option<LongReadAlignment>],
) -> Vec<AlleleSpecificJunction> {
    let (junc_inc, ps_reads) = collect_phased_junction_counts(read_tags, alignments);
    let mut ps_pos: FxHashMap<(u8, u32), Vec<u32>> = FxHashMap::default();
    for v in variants {
        ps_pos
            .entry((v.chrom_id, v.phase_set_1b.unwrap_or(v.pos_0b + 1)))
            .or_default()
            .push(v.pos_0b);
    }
    let mut rows = Vec::new();
    for ((cid, ps, d, a), (h1_inc, h2_inc, strand)) in junc_inc {
        if h1_inc + h2_inc < 2 {
            continue;
        }
        let (h1_exc, h2_exc) = count_exclusion_reads(&ps_reads, (cid, ps), (d, a));
        let psi_h1 = f64::from(h1_inc) / f64::from((h1_inc + h1_exc).max(1));
        let psi_h2 = f64::from(h2_inc) / f64::from((h2_inc + h2_exc).max(1));
        let delta_psi = psi_h1 - psi_h2;
        let p_val = fisher_or_binomial_p(h1_inc, h1_exc, h2_inc, h2_exc);
        let anchor_snp = ps_pos.get(&(cid, ps)).map_or(ps, |p_list| {
            let i = p_list.partition_point(|&p| p < d);
            p_list[i.saturating_sub(1)..(i + 1).min(p_list.len())]
                .iter()
                .min_by_key(|&&p| p.abs_diff(d))
                .map_or(ps, |&p| p + 1)
        });
        if d.abs_diff(anchor_snp) > 100_000 {
            continue;
        }
        rows.push(AlleleSpecificJunction {
            chrom_id: cid,
            donor_pos: d,
            acceptor_pos: a,
            strand,
            phase_set_1b: ps,
            anchor_snp_1b: anchor_snp,
            h1_inc,
            h1_exc,
            h2_inc,
            h2_exc,
            psi_h1,
            psi_h2,
            delta_psi,
            p_value: p_val,
            padj_fdr: p_val,
            classification: AsjClass::BiAllelic,
        });
    }
    rows.sort_by_key(|r| (r.chrom_id, r.donor_pos, r.acceptor_pos, r.phase_set_1b));
    apply_bh_and_classify(&mut rows);
    rows
}

fn collect_phased_junction_counts(
    read_tags: &[Option<(u32, HaplotypeTag)>],
    alignments: &[Option<LongReadAlignment>],
) -> (JuncIncMap, PsReadSpanMap) {
    let mut junc_inc = JuncIncMap::default();
    let mut ps_reads = PsReadSpanMap::default();
    for (aln_opt, tag_opt) in alignments.iter().zip(read_tags.iter()) {
        let (Some(aln), Some((ps, htag))) = (aln_opt, *tag_opt) else {
            continue;
        };
        let jlist: Vec<(u32, u32)> = aln
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        for j in &aln.junctions {
            let e = junc_inc
                .entry((aln.chrom_id, ps, j.donor_pos, j.acceptor_pos))
                .or_insert((0, 0, j.strand));
            e.0 += u32::from(htag == HaplotypeTag::AltH1);
            e.1 += u32::from(htag != HaplotypeTag::AltH1);
        }
        ps_reads
            .entry((aln.chrom_id, ps))
            .or_default()
            .push((htag, aln.start, aln.end, jlist));
    }
    (junc_inc, ps_reads)
}

fn count_exclusion_reads(
    ps_reads: &PsReadSpanMap,
    key: (u8, u32),
    (d, a): (u32, u32),
) -> (u32, u32) {
    let (mut h1_exc, mut h2_exc) = (0u32, 0u32);
    if let Some(rlist) = ps_reads.get(&key) {
        for (htag, r_start, r_end, jlist) in rlist {
            if *r_start < d && *r_end > a && !jlist.contains(&(d, a)) {
                h1_exc += u32::from(*htag == HaplotypeTag::AltH1);
                h2_exc += u32::from(*htag != HaplotypeTag::AltH1);
            }
        }
    }
    (h1_exc, h2_exc)
}

fn fisher_or_binomial_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    if h1_exc + h2_exc == 0 {
        return exact_binomial_two_sided_p(h1_inc, h1_inc + h2_inc);
    }
    let (row1, row2, col1) = (h1_inc + h1_exc, h2_inc + h2_exc, h1_inc + h2_inc);
    let (tot, x_min, x_max) = (row1 + row2, col1.saturating_sub(row2), row1.min(col1));
    let ln_denom = ln_choose(tot, col1);
    let ln_p = |x: u32| ln_choose(row1, x) + ln_choose(row2, col1 - x) - ln_denom;
    let ln_obs = ln_p(h1_inc) + 1e-12;
    (x_min..=x_max)
        .map(&ln_p)
        .filter(|&lp| lp <= ln_obs)
        .map(f64::exp)
        .sum::<f64>()
        .clamp(0.0, 1.0)
}

fn apply_bh_and_classify(rows: &mut [AlleleSpecificJunction]) {
    let p_vals: Vec<f64> = rows.iter().map(|r| r.p_value).collect();
    for (r, q) in rows.iter_mut().zip(benjamini_hochberg_fdr(&p_vals)) {
        r.padj_fdr = q;
        let (n1, n2) = (r.h1_inc + r.h1_exc, r.h2_inc + r.h2_exc);
        let h1_frac = f64::from(n1) / f64::from((n1 + n2).max(1));
        let cis =
            q <= 0.05 && r.delta_psi.abs() >= 0.20 && r.h1_exc + r.h2_exc >= 1 && n1.min(n2) >= 3;
        let ase = q <= 0.05 && (h1_frac - 0.50).abs() >= 0.20 && n1 + n2 >= 3;
        r.classification = [
            AsjClass::BiAllelic,
            AsjClass::AseDriven,
            AsjClass::CisAlleleSpecific,
        ][if cis { 2 } else { usize::from(ase) }];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whole_genome_singleton_keeps_binomial_consistent_hets_and_at_transversions() {
        let cases = [
            (b'A', b'G', 21, 17, 99, true),
            (b'C', b'A', 22, 18, 99, true),
            (b'A', b'T', 20, 20, 99, false),
            (b'G', b'T', 10, 8, 45, false),
        ];
        for (r, a, rc, ac, gq, wg) in cases {
            let mut v = DiscoveredRnaVariant {
                chrom_id: 0,
                pos_0b: 1_000,
                ref_base: r,
                alt_base: a,
                ref_count: rc,
                alt_count: ac,
                depth: rc + ac,
                af: f64::from(ac) / f64::from(rc + ac),
                gq,
                strand: SpliceStrand::Forward,
                class: VariantClass::GermlineHet,
                phase_set_1b: None,
                alt_on_hap1: false,
                linkage_r2: 0.0,
            };
            reclassify_unphased_singleton(&mut v, wg);
            assert_eq!((v.class, v.gq), (VariantClass::GermlineHet, gq));
        }
    }
}
