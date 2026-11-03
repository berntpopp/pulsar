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
use crate::splicing::{HaplotypeTag, SpliceStrand};

pub(crate) fn try_build_hom_alt_variant(
    index: &VariantSplicedIndex,
    (cid, pos, ref_b, alt_b): (u8, u32, u8, u8),
    (ref_cnt, alt_cnt): (u32, u32),
    strand: SpliceStrand,
) -> Option<DiscoveredRnaVariant> {
    let dp = ref_cnt + alt_cnt;
    if dp < 18 || ref_cnt > 0 || strand == SpliceStrand::Unknown {
        return None;
    }
    let af = f64::from(alt_cnt) / f64::from(dp);
    let gq = compute_hom_alt_gq(ref_cnt, alt_cnt);
    if af < 0.95 || gq < 50 || is_rna_mod_motif(index, cid, pos) {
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
        af,
        gq,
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
    let (r, k) = (f64::from(ref_cnt), f64::from(alt_cnt));
    let eps = 0.015_f64;
    let ll_hom_alt = k * (1.0 - eps).ln() + r * eps.ln();
    let ll_het = (k + r) * 0.5_f64.ln();
    let ll_hom_ref = k * eps.ln() + r * (1.0 - eps).ln();
    let llr = (ll_hom_alt - ll_het.max(ll_hom_ref)).max(0.0);
    (llr * 4.342_944_8).round().min(99.0) as u8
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
    for obs in read_obs {
        if obs.len() < 2 {
            continue;
        }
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
    let (mut adj, has_co_snp, has_disc_hc) = build_linkage_adjacency(m, &edges, variants);
    for comp in &connected_components(&adj) {
        if comp.len() >= 2 {
            solve_component_mec(comp, &adj, variants);
        }
    }
    classify_rna_editing(index, variants, &has_co_snp, &has_disc_hc);
    let het_comps = prune_non_het_edges_and_resolve(&mut adj, variants);
    let read_tags = assign_reads_to_phase_sets(num_reads, variants, read_obs, alignments);
    let mut phase_sets = Vec::new();
    for comp in &het_comps {
        if comp.len() >= 2
            && let Some(ps) = summarize_component(comp, variants, read_obs, &read_tags)
        {
            phase_sets.push(ps);
        }
    }
    (phase_sets, read_tags)
}

fn prune_non_het_edges_and_resolve(
    adj: &mut [Vec<(usize, i32)>],
    variants: &mut [DiscoveredRnaVariant],
) -> Vec<Vec<usize>> {
    for (u, neighbors) in adj.iter_mut().enumerate() {
        if variants[u].class == VariantClass::GermlineHet {
            neighbors.retain(|&(v, _)| variants[v].class == VariantClass::GermlineHet);
        } else {
            neighbors.clear();
        }
    }
    for v in variants.iter_mut() {
        v.phase_set_1b = None;
        v.alt_on_hap1 = false;
    }
    let het_comps = connected_components(adj);
    for comp in &het_comps {
        if comp.len() >= 2 {
            solve_component_mec(comp, adj, variants);
        }
    }
    let is_orphan = |v: &DiscoveredRnaVariant| {
        v.class == VariantClass::GermlineHet
            && v.phase_set_1b.is_none()
            && v.linkage_r2 >= 0.65
            && v.depth <= 10
    };
    let orphans: Vec<usize> = (0..variants.len())
        .filter(|&u| is_orphan(&variants[u]))
        .collect();
    for &u in &orphans {
        if orphans.iter().any(|&v| {
            v != u
                && variants[u].chrom_id == variants[v].chrom_id
                && variants[u].pos_0b.abs_diff(variants[v].pos_0b) <= 5_000
        }) {
            variants[u].class = VariantClass::RnaEditAtoI;
        }
    }
    het_comps
}

type LinkageGraph = (Vec<Vec<(usize, i32)>>, Vec<bool>, Vec<bool>);

fn build_linkage_adjacency(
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
        if r2 >= 0.65 && bi_hap {
            if variants[u].depth < 12 || (variants[v].alt_count >= 3 && strong_hap) {
                best_r2[u] = best_r2[u].max(r2);
            }
            if variants[v].depth < 12 || (variants[u].alt_count >= 3 && strong_hap) {
                best_r2[v] = best_r2[v].max(r2);
            }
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
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        let mut comp = Vec::new();
        let mut queue = vec![start];
        visited[start] = true;
        while let Some(u) = queue.pop() {
            comp.push(u);
            for &(v, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    queue.push(v);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

fn build_kruskal_spanning_tree(
    comp: &[usize],
    adj: &[Vec<(usize, i32)>],
    n: usize,
) -> Vec<Vec<(usize, i32)>> {
    let mut cand_edges = Vec::new();
    for &u in comp {
        for &(v, j_uv) in &adj[u] {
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
    let mut parent: Vec<usize> = (0..n).collect();
    let find_root = |parent: &mut [usize], mut x: usize| {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };
    let mut tree_adj = vec![Vec::new(); n];
    for (u, v, j_uv) in cand_edges {
        let ru = find_root(&mut parent, u);
        let rv = find_root(&mut parent, v);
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
    let root = comp[0];
    let ps_1b = variants[root].pos_0b + 1;
    let tree_adj = build_kruskal_spanning_tree(comp, adj, variants.len());
    let mut assigned = vec![false; variants.len()];
    let mut hap = vec![false; variants.len()];
    assigned[root] = true;
    hap[root] = true; // Root SNP: ALT on H1 (1|0)
    let mut stack = vec![root];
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
        for &u in &comp[1..] {
            let score: i32 = adj[u]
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
    for &u in comp {
        variants[u].phase_set_1b = Some(ps_1b);
        variants[u].alt_on_hap1 = hap[u];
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
        let has_gtf = index.chroms.len() > 1
            && index
                .chroms
                .get(usize::from(v.chrom_id))
                .is_some_and(|c| !c.annotated_donors.is_empty());
        let hc_unphased =
            v.depth >= 25 && v.alt_count >= 10 && (0.37..=0.60).contains(&v.af) && v.gq >= 95;
        let weak_phase = has_co_snp[idx] && v.linkage_r2 < 0.45 && !hc_unphased;
        let low_af_unphased =
            v.phase_set_1b.is_none() && (v.af < 0.35 || (has_gtf && !hc_unphased));
        let disc_hc = v.depth >= 12 && has_disc_hc[idx] && (!hc_unphased || v.af < 0.50);
        let weak_tr_ps =
            v.phase_set_1b.is_some() && !has_tv && (hc_partners < 2 || v.linkage_r2 < 0.75);
        let mod_motif = v.depth >= 12
            && v.linkage_r2 < 0.70
            && v.af < 0.40
            && is_rna_mod_motif(index, v.chrom_id, v.pos_0b);
        let any_strand = has_gtf && (disc_hc || (weak_tr_ps && same_tr_pair && v.gq < 30));
        let (is_atoi, is_ctou) = is_editing_base_pair(v, weak_phase || weak_tr_ps, any_strand);
        if (is_atoi || is_ctou)
            && (weak_phase || low_af_unphased || disc_hc || weak_tr_ps || mod_motif)
        {
            v.class = if is_atoi {
                VariantClass::RnaEditAtoI
            } else {
                VariantClass::RnaEditCtoU
            };
            v.phase_set_1b = None;
            v.alt_on_hap1 = false;
        } else if has_gtf && v.phase_set_1b.is_none() && !hc_unphased {
            v.class = if matches!((v.ref_base, v.alt_base), (b'A', b'G') | (b'T', b'C')) {
                VariantClass::RnaEditAtoI
            } else {
                VariantClass::RnaEditCtoU
            };
        }
    }
}

fn is_rna_mod_motif(index: &VariantSplicedIndex, cid: u8, pos: u32) -> bool {
    let Some(chr) = index.chroms.get(cid as usize) else {
        return false;
    };
    let p = pos as usize;
    if p < 2 || p + 3 > chr.ref_seq.len() {
        return false;
    }
    let w = &chr.ref_seq[p - 2..=p + 2];
    let drach = (matches!(w[0].to_ascii_uppercase(), b'A' | b'G' | b'T')
        && matches!(w[1].to_ascii_uppercase(), b'A' | b'G')
        && w[2].eq_ignore_ascii_case(&b'A')
        && w[3].eq_ignore_ascii_case(&b'C')
        && matches!(w[4].to_ascii_uppercase(), b'A' | b'C' | b'T'))
        || w.windows(2).any(|d| {
            d.eq_ignore_ascii_case(b"AC")
                || d.eq_ignore_ascii_case(b"GT")
                || d.eq_ignore_ascii_case(b"CG")
        });
    let pyr = w
        .iter()
        .filter(|b| matches!(b.to_ascii_uppercase(), b'C' | b'T'))
        .count();
    drach || !(2..=3).contains(&pyr)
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
            if v.class != VariantClass::GermlineHet {
                continue;
            }
            let key = v
                .phase_set_1b
                .map_or((false, v.pos_0b + 1), |ps| (true, ps));
            let matches_h1 = if key.0 {
                is_alt == v.alt_on_hap1
            } else {
                is_alt
            };
            if let Some((_, h1, h2)) = ps_votes.iter_mut().find(|(k, _, _)| *k == key) {
                *h1 += i32::from(matches_h1);
                *h2 += i32::from(!matches_h1);
            } else {
                ps_votes.push((key, i32::from(matches_h1), i32::from(!matches_h1)));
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
            let htag = if h1_votes > h2_votes {
                HaplotypeTag::AltH1
            } else {
                HaplotypeTag::RefH2
            };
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
        if rps != ps_1b {
            continue;
        }
        h1_reads += u32::from(htag == HaplotypeTag::AltH1);
        h2_reads += u32::from(htag != HaplotypeTag::AltH1);
        for &(v_idx, is_alt) in obs {
            let v = &variants[v_idx];
            if v.phase_set_1b == Some(ps_1b) {
                let on_h1 = is_alt == v.alt_on_hap1;
                if (htag == HaplotypeTag::AltH1) != on_h1 {
                    mec += 1;
                }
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
        let anchor_snp = variants
            .iter()
            .filter(|v| v.chrom_id == cid && (v.phase_set_1b == Some(ps) || v.pos_0b + 1 == ps))
            .min_by_key(|v| v.pos_0b.abs_diff(d))
            .map_or(ps, |v| v.pos_0b + 1);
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

fn fisher_exact_two_sided_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    let (row1, row2, col1) = (h1_inc + h1_exc, h2_inc + h2_exc, h1_inc + h2_inc);
    let tot = row1 + row2;
    if tot == 0 {
        return 1.0;
    }
    let x_min = col1.saturating_sub(row2);
    let x_max = row1.min(col1);
    let ln_denom = ln_choose(tot, col1);
    let ln_p = |x: u32| ln_choose(row1, x) + ln_choose(row2, col1 - x) - ln_denom;
    let ln_obs = ln_p(h1_inc) + 1e-12;
    let mut p_sum = 0.0_f64;
    for x in x_min..=x_max {
        let lp = ln_p(x);
        if lp <= ln_obs {
            p_sum += lp.exp();
        }
    }
    p_sum.clamp(0.0, 1.0)
}

fn fisher_or_binomial_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    if h1_exc + h2_exc > 0 {
        fisher_exact_two_sided_p(h1_inc, h1_exc, h2_inc, h2_exc)
    } else {
        exact_binomial_two_sided_p(h1_inc, h1_inc + h2_inc)
    }
}

#[expect(clippy::cast_precision_loss, reason = "usize ranks fit in f64")]
fn apply_bh_and_classify(rows: &mut [AlleleSpecificJunction]) {
    let m = rows.len();
    if m == 0 {
        return;
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&i, &j| rows[i].p_value.total_cmp(&rows[j].p_value));
    let mut prev_q = 1.0_f64;
    for (rank_rev, &idx) in order.iter().enumerate().rev() {
        let rank = (rank_rev + 1) as f64;
        let q = ((rows[idx].p_value * m as f64) / rank).min(prev_q).min(1.0);
        rows[idx].padj_fdr = q;
        prev_q = q;
    }
    for r in rows.iter_mut() {
        let n1 = r.h1_inc + r.h1_exc;
        let n2 = r.h2_inc + r.h2_exc;
        let h1_frac = f64::from(n1) / f64::from((n1 + n2).max(1));
        if r.padj_fdr <= 0.05
            && r.delta_psi.abs() >= 0.20
            && (r.h1_exc + r.h2_exc) >= 1
            && n1 >= 3
            && n2 >= 3
        {
            r.classification = AsjClass::CisAlleleSpecific;
        } else if r.padj_fdr <= 0.05 && (h1_frac - 0.50).abs() >= 0.20 && (n1 + n2) >= 3 {
            r.classification = AsjClass::AseDriven;
        } else {
            r.classification = AsjClass::BiAllelic;
        }
    }
}
