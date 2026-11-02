//! Condensed bipartite `MEC`/Max-Cut haplotype solver, `ADAR` `A-to-I` / `APOBEC` `C-to-U`
//! linkage discriminator, read haplotagger, and `2x2` `ASJ`/`ASE` caller with BH-FDR.

use rustc_hash::FxHashMap;

use crate::aligner_long::LongReadAlignment;
use crate::phasing::{
    AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, PhaseSetSummary, ReadVarObs,
    VariantClass,
};
use crate::splicing::{HaplotypeTag, SpliceStrand};

pub(crate) fn solve_phase_sets_and_tag_reads(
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
    let (adj, has_co_snp) = build_linkage_adjacency(m, &edges, variants);
    let comps = connected_components(&adj);
    let mut phase_sets = Vec::new();
    for comp in &comps {
        if comp.len() >= 2 {
            solve_component_mec(comp, &adj, variants);
        }
    }
    classify_rna_editing(variants, &has_co_snp);
    let read_tags = assign_reads_to_phase_sets(num_reads, variants, read_obs, alignments);
    for comp in &comps {
        if comp.len() >= 2
            && let Some(ps) = summarize_component(comp, variants, read_obs, &read_tags)
        {
            phase_sets.push(ps);
        }
    }
    (phase_sets, read_tags)
}

fn build_linkage_adjacency(
    m: usize,
    edges: &FxHashMap<(usize, usize), [u32; 4]>,
    variants: &mut [DiscoveredRnaVariant],
) -> (Vec<Vec<(usize, i32)>>, Vec<bool>) {
    let mut adj = vec![Vec::new(); m];
    let mut best_r2 = vec![0.0_f64; m];
    let mut has_co_snp = vec![false; m];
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
        best_r2[u] = best_r2[u].max(r2);
        best_r2[v] = best_r2[v].max(r2);
        let bi_hap = (d > 0.0 && n11 >= 1 && n00 >= 1) || (d < 0.0 && n10 >= 1 && n01 >= 1);
        if r2 >= 0.25 && bi_hap {
            let j_uv = (n00 + n11).cast_signed() - (n10 + n01).cast_signed();
            adj[u].push((v, j_uv));
            adj[v].push((u, j_uv));
        }
    }
    for (v, r2) in variants.iter_mut().zip(best_r2) {
        v.linkage_r2 = r2;
    }
    (adj, has_co_snp)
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

fn solve_component_mec(
    comp: &[usize],
    adj: &[Vec<(usize, i32)>],
    variants: &mut [DiscoveredRnaVariant],
) {
    let root = comp[0];
    let ps_1b = variants[root].pos_0b + 1;
    let mut assigned = vec![false; variants.len()];
    let mut hap = vec![false; variants.len()];
    assigned[root] = true;
    hap[root] = true; // Root SNP: ALT on H1 (1|0)
    let mut stack = vec![root];
    while let Some(u) = stack.pop() {
        for &(v, j_uv) in &adj[u] {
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

fn classify_rna_editing(variants: &mut [DiscoveredRnaVariant], has_co_snp: &[bool]) {
    for (v, &co_snp) in variants.iter_mut().zip(has_co_snp.iter()) {
        let is_atoi =
            (v.strand != SpliceStrand::Reverse && v.ref_base == b'A' && v.alt_base == b'G')
                || (v.strand == SpliceStrand::Reverse && v.ref_base == b'T' && v.alt_base == b'C');
        let is_ctou =
            (v.strand != SpliceStrand::Reverse && v.ref_base == b'C' && v.alt_base == b'T')
                || (v.strand == SpliceStrand::Reverse && v.ref_base == b'G' && v.alt_base == b'A');
        let weak_phase = co_snp && v.linkage_r2 < 0.45;
        let low_af_unphased = v.phase_set_1b.is_none() && v.af < 0.35;
        if is_atoi && (weak_phase || low_af_unphased) {
            v.class = VariantClass::RnaEditAtoI;
            v.phase_set_1b = None;
        } else if is_ctou && (weak_phase || low_af_unphased) {
            v.class = VariantClass::RnaEditCtoU;
            v.phase_set_1b = None;
        }
    }
}

fn assign_reads_to_phase_sets(
    num_reads: usize,
    variants: &[DiscoveredRnaVariant],
    read_obs: &ReadVarObs,
    alignments: &mut [Option<LongReadAlignment>],
) -> Vec<Option<(u32, HaplotypeTag)>> {
    let mut tags = vec![None; num_reads];
    for r_idx in 0..num_reads {
        let obs = &read_obs[r_idx];
        if obs.is_empty() {
            continue;
        }
        let mut h1_votes = 0i32;
        let mut h2_votes = 0i32;
        let mut chosen_ps = None;
        for &(v_idx, is_alt) in obs {
            let v = &variants[v_idx];
            if v.class != VariantClass::GermlineHet {
                continue;
            }
            let ps = v.phase_set_1b.unwrap_or(v.pos_0b + 1);
            if chosen_ps.is_none() || v.phase_set_1b.is_some() {
                chosen_ps = Some(ps);
            }
            let matches_h1 = if v.phase_set_1b.is_some() {
                is_alt == v.alt_on_hap1
            } else {
                is_alt
            };
            if matches_h1 {
                h1_votes += 1;
            } else {
                h2_votes += 1;
            }
        }
        if let Some(ps) = chosen_ps
            && h1_votes != h2_votes
        {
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
        if htag == HaplotypeTag::AltH1 {
            h1_reads += 1;
        } else {
            h2_reads += 1;
        }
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
            if htag == HaplotypeTag::AltH1 {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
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
                if *htag == HaplotypeTag::AltH1 {
                    h1_exc += 1;
                } else {
                    h2_exc += 1;
                }
            }
        }
    }
    (h1_exc, h2_exc)
}

fn fisher_or_binomial_p(h1_inc: u32, h1_exc: u32, h2_inc: u32, h2_exc: u32) -> f64 {
    if h1_exc + h2_exc > 0 && h1_inc + h1_exc > 0 && h2_inc + h2_exc > 0 {
        let total_n = f64::from(h1_inc + h1_exc + h2_inc + h2_exc);
        let num =
            f64::from(((h1_inc * h2_exc).cast_signed() - (h1_exc * h2_inc).cast_signed()).abs());
        let den = (f64::from(h1_inc + h1_exc)
            * f64::from(h2_inc + h2_exc)
            * f64::from(h1_inc + h2_inc)
            * f64::from(h1_exc + h2_exc))
        .sqrt()
        .max(1e-9);
        let z_score = (num / den) * total_n.sqrt();
        (-0.5 * z_score * z_score).exp().clamp(1e-12, 1.0)
    } else {
        let tot = f64::from(h1_inc + h2_inc);
        let diff = f64::from((h1_inc.cast_signed() - h2_inc.cast_signed()).abs());
        let z_score = diff / tot.sqrt().max(1.0);
        (-0.5 * z_score * z_score).exp().clamp(1e-12, 1.0)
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
        if r.delta_psi.abs() >= 0.20 && (r.h1_exc + r.h2_exc) >= 1 && (n1 + n2) >= 3 {
            r.classification = AsjClass::CisAlleleSpecific;
        } else if (h1_frac - 0.50).abs() >= 0.20 && (n1 + n2) >= 3 {
            r.classification = AsjClass::AseDriven;
        } else {
            r.classification = AsjClass::BiAllelic;
        }
    }
}
