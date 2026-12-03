//! Condensed bipartite `MEC`/Max-Cut haplotype solver, `ADAR` `A-to-I` / `APOBEC` `C-to-U`
//! linkage discriminator, read haplotagger, and `2x2` `ASJ`/`ASE` caller with BH-FDR.

use rustc_hash::FxHashMap;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::phasing::{
    AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, PhaseSetSummary, ReadVarObs,
    VariantClass,
};
use crate::splicing::{HaplotypeTag, SpliceStrand};
use crate::stats::{
    apply_bh_and_classify, compute_hom_alt_gq, exact_binomial_two_sided_p, fisher_or_binomial_p,
};

pub(crate) fn try_build_hom_alt_variant(
    index: &VariantSplicedIndex,
    (cid, pos, ref_b, alt_b): (u8, u32, u8, u8),
    (ref_cnt, alt_cnt): (u32, u32),
    strand: SpliceStrand,
) -> Option<DiscoveredRnaVariant> {
    let dp = ref_cnt + alt_cnt;
    if dp < 8 || ref_cnt > 0 || strand == SpliceStrand::Unknown {
        return None;
    }
    let v = DiscoveredRnaVariant {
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
    };
    // Only a strand-consistent A-to-I / C-to-U pair can be an editing artefact (#346).
    let (atoi, ctou) = is_editing_base_pair(&v, false, false);
    ((!atoi && !ctou) || (dp >= 18 && !is_rna_mod_motif(index, cid, pos))).then_some(v)
}

pub(crate) fn solve_phase_sets_and_tag_reads(
    index: &VariantSplicedIndex,
    num_reads: usize,
    variants: &mut [DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
) -> (Vec<PhaseSetSummary>, Vec<Option<(u32, HaplotypeTag)>>) {
    let edges = collect_pair_edges(read_obs, variants, false);
    let whole_genome = index.is_whole_genome();
    let (adj, has_co_snp, has_disc_hc) =
        build_linkage_adjacency(whole_genome, variants.len(), &edges, variants);
    for comp in &connected_components(&adj) {
        if comp.len() >= 2 {
            solve_component_mec(comp, &adj, variants);
        }
    }
    classify_rna_editing(index, variants, &has_co_snp, &has_disc_hc);
    let het_comps = prune_non_het_edges_and_resolve(whole_genome, read_obs, variants);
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
    whole_genome: bool,
    read_obs: &ReadVarObs,
    variants: &mut [DiscoveredRnaVariant],
) -> Vec<Vec<usize>> {
    let het_edges = collect_pair_edges(read_obs, variants, true);
    let (adj, _, _) = build_linkage_adjacency(whole_genome, variants.len(), &het_edges, variants);
    for v in variants.iter_mut() {
        (v.phase_set_1b, v.alt_on_hap1) = (None, false);
    }
    let het_comps = connected_components(&adj);
    for comp in &het_comps {
        if comp.len() >= 2 && (!whole_genome || comp.iter().any(|&u| variants[u].gq >= 55)) {
            solve_component_mec(comp, &adj, variants);
        }
    }
    for v in variants.iter_mut() {
        reclassify_unphased_singleton(v, whole_genome);
    }
    het_comps
}

pub(crate) fn reclassify_unphased_singleton(v: &mut DiscoveredRnaVariant, whole_genome: bool) {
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

fn edge_linkage_stats([n00, n01, n10, n11]: [u32; 4]) -> (f64, f64, i32, bool) {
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
    // Retain standard r^2 >= 0.65 edges plus ASE-skewed diploid edges where discordant reads stay
    // <= 10% of total AND strictly below the minor concordant haplotype count (>= 2, r^2 >= 0.35).
    let ase_skew_ok = r2 >= 0.35 && minor_conc >= 2 && disc < minor_conc && disc * 10 <= tot;
    let edge_ok = r2 >= 0.65 || ase_skew_ok;
    (d, r2, cis.cast_signed() - trans.cast_signed(), edge_ok)
}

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
    for (&(u, v), &counts) in edges {
        let [n00, n01, n10, n11] = counts;
        let tot = n00 + n01 + n10 + n11;
        if tot < 2 {
            continue;
        }
        has_co_snp[u] = true;
        has_co_snp[v] = true;
        let (d, r2, j_uv, disc_ok) = edge_linkage_stats(counts);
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
        let valid_pair = variants[u].gq >= 20
            && variants[u].af >= 0.30
            && variants[v].gq >= 20
            && variants[v].af >= 0.30;
        let bi_hap =
            valid_pair && ((d > 0.0 && n11 >= 1 && n00 >= 1) || (d < 0.0 && n10 >= 1 && n01 >= 1));
        let strong_hap = (d > 0.0 && n11 >= 2 && n00 >= 2) || (d < 0.0 && n10 >= 2 && n01 >= 2);
        let u_ok = variants[u].depth < 12 || strong_hap;
        let v_ok = variants[v].depth < 12 || strong_hap;
        if disc_ok && bi_hap && (!whole_genome || (u_ok && v_ok)) {
            best_r2[u] = best_r2[u].max(if u_ok { r2 } else { 0.0 });
            best_r2[v] = best_r2[v].max(if v_ok { r2 } else { 0.0 });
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
    let r_ok = any_strand
        || v.strand == SpliceStrand::Reverse
        || (v.strand == SpliceStrand::Unknown && unk_ok);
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
                a.haplotype = htag;
                a.phase_set = ps;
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

type JuncIncMap = FxHashMap<(u8, u32, u32, u32), (u32, u32, SpliceStrand)>;
type PhasedReadSpan = (HaplotypeTag, u32, u32, Vec<(u32, u32)>, Vec<(u32, u32)>);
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
        if d.abs_diff(anchor_snp.saturating_sub(1)) > 100_000 {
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
        let spans: Vec<(u32, u32)> = aln.spans.iter().map(|s| (s.start, s.end)).collect();
        ps_reads
            .entry((aln.chrom_id, ps))
            .or_default()
            .push((htag, aln.start, aln.end, jlist, spans));
    }
    (junc_inc, ps_reads)
}

fn count_exclusion_reads(
    ps_reads: &PsReadSpanMap,
    key: (u8, u32),
    (d, a): (u32, u32),
) -> (u32, u32) {
    let (mut h1_exc, mut h2_exc) = (0u32, 0u32);
    for (htag, r_start, r_end, jlist, spans) in ps_reads.get(&key).into_iter().flatten() {
        let crosses_boundary = spans
            .iter()
            .any(|&(s_start, s_end)| (s_start <= d && s_end > d) || (s_start < a && s_end >= a))
            || jlist
                .iter()
                .any(|&(jd, ja)| (jd <= d && ja >= a) || jd == d || ja == a);
        if *r_start < d && *r_end > a && !jlist.contains(&(d, a)) && crosses_boundary {
            h1_exc += u32::from(*htag == HaplotypeTag::AltH1);
            h2_exc += u32::from(*htag != HaplotypeTag::AltH1);
        }
    }
    (h1_exc, h2_exc)
}

#[cfg(test)]
#[path = "phasing_mec_tests.rs"]
mod tests;

#[cfg(test)]
mod edge_gate_tests {
    use super::*;

    #[test]
    fn discordant_fraction_gate_retains_ase_skewed_edge() {
        let mk = |pos_0b| DiscoveredRnaVariant {
            chrom_id: 0,
            pos_0b,
            ref_base: b'C',
            alt_base: b'G',
            ref_count: 10,
            alt_count: 20,
            depth: 30,
            af: 0.45,
            gq: 90,
            strand: SpliceStrand::Forward,
            class: VariantClass::GermlineHet,
            phase_set_1b: None,
            alt_on_hap1: false,
            linkage_r2: 0.0,
        };
        let mut vars = vec![mk(100), mk(200)];
        let mut edges = FxHashMap::from_iter([((0, 1), [2, 0, 1, 20])]);
        let (a1, _, d1) = build_linkage_adjacency(true, 2, &edges, &mut vars);
        assert_eq!((&a1[0][..], &d1[..]), (&[(1, 21)][..], &[false, false][..]));
        edges.insert((0, 1), [2, 0, 3, 20]);
        let (a2, _, d2) = build_linkage_adjacency(true, 2, &edges, &mut vars);
        assert_eq!((a2[0].len(), &d2[..]), (0, &[true, true][..]));
        // Skewed low-r^2 noise (discordant >= minor concordant) must NOT form a linkage edge.
        edges.insert((0, 1), [40, 2, 2, 2]);
        let (a3, _, d3) = build_linkage_adjacency(true, 2, &edges, &mut vars);
        assert_eq!((a3[0].len(), &d3[..]), (0, &[true, true][..]));
    }
}
