//! Phase-aware exonic + junction `ASE` combiner, inline Toxic Pseudoexon (`CrypticPseudoexon`)
//! & `NMD`-coupled `ASE` detector, and multi-sample Case vs. Control differential expression (`DE`).

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::index::RefAltCacheBlock;
use crate::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use crate::phasing_indel::{DiscoveredRnaIndel, exact_binomial_two_sided_p, ln_gamma};
use crate::quant::{GeneQuantIndex, GeneQuantRecord, exon_overlap};
use crate::splicing::{
    AlignedSpan, Fraser2JaccardRow, HaplotypeTag, SpliceStrand, benjamini_hochberg_fdr,
};

const MIN_NON_OVERLAP_DIST_BP: u32 = 300;
const MIN_PSEUDOEXON_LEN: u32 = 15;
const MAX_PSEUDOEXON_LEN: u32 = 300;
const MIN_ASE_DEPTH: u32 = 5;

type PhasedSiteList = Vec<(u32, u32, u32)>;

/// Classification of a called transcriptomic variant site.
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum VariantClassification {
    #[default]
    GermlineSnp,
    GermlineIndel,
    GermlineHomAlt,
    RnaEditAtoI,
    RnaEditCtoU,
    Other,
}

impl From<VariantClass> for VariantClassification {
    fn from(vc: VariantClass) -> Self {
        match vc {
            VariantClass::GermlineHet => Self::GermlineSnp,
            VariantClass::GermlineHomAlt => Self::GermlineHomAlt,
            VariantClass::RnaEditAtoI => Self::RnaEditAtoI,
            VariantClass::RnaEditCtoU => Self::RnaEditCtoU,
        }
    }
}

/// Unified variant call record emitted by short-read VCF genotyping or native long-read phasing.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CalledVariant {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub ref_count: u32,
    pub alt_count: u32,
    pub classification: VariantClassification,
    pub genotype: String,
    pub phase_set_1b: Option<u32>,
    pub gq: u8,
}

impl Default for CalledVariant {
    fn default() -> Self {
        Self {
            chrom_id: 0,
            pos_0b: 0,
            ref_allele: vec![b'N'],
            alt_allele: vec![b'N'],
            ref_count: 0,
            alt_count: 0,
            classification: VariantClassification::GermlineSnp,
            genotype: String::from("0/1"),
            phase_set_1b: None,
            gq: 60,
        }
    }
}

fn fmt_phased_gt(phase_set_1b: Option<u32>, alt_on_hap1: bool, hom_alt: bool) -> String {
    if hom_alt {
        return String::from("1/1");
    }
    String::from(
        ["0/1", "0|1", "1|0"][usize::from(phase_set_1b.is_some()) * (1 + usize::from(alt_on_hap1))],
    )
}

impl CalledVariant {
    /// Convert a [`DiscoveredRnaVariant`] into a unified [`CalledVariant`].
    #[must_use]
    pub fn from_discovered_snp(v: &DiscoveredRnaVariant) -> Self {
        let hom = v.class == VariantClass::GermlineHomAlt;
        Self {
            chrom_id: v.chrom_id,
            pos_0b: v.pos_0b,
            ref_allele: vec![v.ref_base],
            alt_allele: vec![v.alt_base],
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            classification: VariantClassification::from(v.class),
            genotype: fmt_phased_gt(v.phase_set_1b, v.alt_on_hap1, hom),
            phase_set_1b: v.phase_set_1b,
            gq: v.gq,
        }
    }

    /// Convert a [`DiscoveredRnaIndel`] into a unified [`CalledVariant`].
    #[must_use]
    pub fn from_discovered_indel(v: &DiscoveredRnaIndel) -> Self {
        Self {
            chrom_id: v.chrom_id,
            pos_0b: v.pos_0b,
            ref_allele: v.ref_allele.clone(),
            alt_allele: v.alt_allele.clone(),
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            classification: VariantClassification::GermlineIndel,
            genotype: fmt_phased_gt(v.phase_set_1b, v.alt_on_hap1, false),
            phase_set_1b: v.phase_set_1b,
            gq: v.gq,
        }
    }

    /// Convert all SNPs and indels in a [`NativePhasingReport`] into sorted [`CalledVariant`] records.
    #[must_use]
    pub fn from_phasing_report(report: &NativePhasingReport) -> Vec<Self> {
        let mut out: Vec<Self> = report
            .variants
            .iter()
            .map(Self::from_discovered_snp)
            .chain(report.indels.iter().map(Self::from_discovered_indel))
            .collect();
        out.sort_by_key(|v| (v.chrom_id, v.pos_0b));
        out
    }

    /// Orient `(h1_count, h2_count, phase_set_1b)` for heterozygous germline variants.
    #[must_use]
    pub fn phased_h1_h2_counts(&self) -> Option<(u32, u32, Option<u32>)> {
        if !matches!(
            self.classification,
            VariantClassification::GermlineSnp | VariantClassification::GermlineIndel
        ) || self.ref_count + self.alt_count == 0
        {
            return None;
        }
        let ps = Some(self.phase_set_1b.unwrap_or(1));
        match self.genotype.trim() {
            "1|0" => Some((self.alt_count, self.ref_count, ps)),
            "0|1" => Some((self.ref_count, self.alt_count, ps)),
            "0/1" | "1/0" => Some((self.alt_count, self.ref_count, self.phase_set_1b)),
            _ => None,
        }
    }
}

/// Candidate deep-intronic cryptic / toxic pseudoexon (`15..=300 bp`) coupled with `ASJ` and `NMD` `ASE`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ToxicExonCandidate {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub pseudoexon_start: u32,
    pub pseudoexon_end: u32,
    pub downstream_acceptor: u32,
    pub pseudo_len: u32,
    pub is_frameshift: bool,
    pub left_split_count: u32,
    pub right_split_count: u32,
    pub canonical_skip_count: u32,
    pub h1_alt_count: u32,
    pub h2_ref_count: u32,
    pub asj_h1_fraction: f64,
    pub ase_alt_fraction: f64,
    pub ase_padj_fdr: f64,
    pub nmd_coupled_ase: bool,
}

/// Multi-sample Case vs. Control differential expression (`DE`) and `NMD`-`ASE` call per gene.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DifferentialGeneCall {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub control_mean_tpm: f64,
    pub case_mean_tpm: f64,
    pub log2_fold_change: f64,
    pub t_stat: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    pub case_ase_alt_fraction: f64,
    pub case_ase_padj_fdr: f64,
    pub nmd_coupled_ase: bool,
    pub is_significant_de: bool,
}

fn collect_overlapped_het_snps(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    spans: &[AlignedSpan],
    out: &mut [(u32, bool); 8],
) -> usize {
    let Some(chr) = index
        .chroms
        .get(usize::from(chrom_id))
        .filter(|c| !c.alt_seq.is_empty())
    else {
        return 0;
    };
    let (n, mut cnt) = (chr.ref_seq.len(), 0usize);
    for sp in spans {
        let (mut cur, end) = ((sp.start as usize).min(n), (sp.end as usize).min(n));
        while cur < end {
            let k = (end - cur).min(64);
            let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&chr.blocks, cur);
            let mut diff = ((rl ^ al) | (rh ^ ah)) & (u64::MAX >> (64 - k));
            while diff != 0 && cnt < out.len() {
                let p = cur + diff.trailing_zeros() as usize;
                let h2 = chr.alt_seq.get(p).is_some_and(u8::is_ascii_lowercase);
                if let Ok(p_u32) = u32::try_from(p) {
                    (out[cnt], cnt) = ((p_u32, h2), cnt + 1);
                }
                diff &= diff - 1;
            }
            cur += k;
        }
    }
    cnt
}

/// Record a fragment's `H1`/`H2` allele observation across overlapped VCF SNP sites.
pub(crate) fn record_vcf_snp_obs(
    index: &VariantSplicedIndex,
    chrom_id: u8,
    spans: &[AlignedSpan],
    alt_hits: u16,
    snp_counts: &mut FxHashMap<(u8, u32), (u32, u32)>,
) -> HaplotypeTag {
    let mut sites = [(0u32, false); 8];
    let k = collect_overlapped_het_snps(index, chrom_id, spans, &mut sites);
    if k == 0 {
        return [HaplotypeTag::Unknown, HaplotypeTag::AltH1][usize::from(alt_hits > 0)];
    }
    let hits = usize::from(alt_hits);
    let n_h1 = sites[..k].iter().filter(|&&(_, h2)| !h2).count();
    let n_h2 = k - n_h1;
    for &(pos_0b, alt_on_h2) in &sites[..k] {
        let is_alt = match () {
            () if hits == 0 => Some(false),
            () if hits >= k => Some(true),
            () if n_h1 != n_h2 && hits == n_h1 => Some(!alt_on_h2),
            () if n_h1 != n_h2 && hits == n_h2 => Some(alt_on_h2),
            () => None,
        };
        if let Some(a) = is_alt {
            let e = snp_counts.entry((chrom_id, pos_0b)).or_insert((0, 0));
            (e.0, e.1) = (e.0 + u32::from(!a), e.1 + u32::from(a));
        }
    }
    if k > 1 && n_h1 != n_h2 && (hits == n_h1 || hits == n_h2) {
        [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from(hits == n_h1)]
    } else if (n_h2 == 0) ^ (n_h1 == 0) {
        [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from((hits > 0) ^ (n_h1 == 0))]
    } else {
        HaplotypeTag::Unknown
    }
}

/// Convert accumulated per-site `(ref_count, alt_count)` observations into sorted [`CalledVariant`] records.
#[must_use]
pub(crate) fn finalize_vcf_variant_calls(
    chroms: &[IndexedChrom],
    shard_maps: Vec<FxHashMap<(u8, u32), (u32, u32)>>,
) -> Vec<CalledVariant> {
    let mut merged: BTreeMap<(u8, u32), (u32, u32)> = BTreeMap::new();
    for (key, (r_cnt, a_cnt)) in shard_maps.into_iter().flatten() {
        let e = merged.entry(key).or_insert((0, 0));
        (e.0, e.1) = (e.0 + r_cnt, e.1 + a_cnt);
    }
    merged
        .into_iter()
        .filter(|&(_, (r, a))| r + a > 0)
        .map(|((chrom_id, pos_0b), (ref_count, alt_count))| {
            let p = pos_0b as usize;
            let (ref_b, raw_alt) = chroms
                .get(usize::from(chrom_id))
                .and_then(|c| Some((*c.ref_seq.get(p)?, *c.alt_bytes().get(p)?)))
                .unwrap_or((b'N', b'N'));
            let gt = ["1|0", "0|1"][usize::from(raw_alt.is_ascii_lowercase())];
            CalledVariant {
                chrom_id,
                pos_0b,
                ref_allele: vec![ref_b],
                alt_allele: vec![raw_alt.to_ascii_uppercase()],
                ref_count,
                alt_count,
                phase_set_1b: Some(1),
                genotype: String::from(gt),
                ..CalledVariant::default()
            }
        })
        .collect()
}

fn sum_non_overlapping_phase_block(sites: &mut [(u32, u32, u32)]) -> (u32, u32, Vec<u32>) {
    sites.sort_unstable_by_key(|&(pos, h1, h2)| (pos, core::cmp::Reverse(h1 + h2)));
    let (mut tot_h1, mut tot_h2, mut positions, mut idx) = (0u32, 0u32, Vec::new(), 0usize);
    while idx < sites.len() {
        let (anchor_pos, (mut best_pos, mut best_h1, mut best_h2)) = (sites[idx].0, sites[idx]);
        idx += 1;
        while idx < sites.len() && sites[idx].0 < anchor_pos.saturating_add(MIN_NON_OVERLAP_DIST_BP)
        {
            let (p, h1, h2) = sites[idx];
            if (h1 + h2, h1.abs_diff(h2)) > (best_h1 + best_h2, best_h1.abs_diff(best_h2)) {
                (best_pos, best_h1, best_h2) = (p, h1, h2);
            }
            idx += 1;
        }
        (tot_h1, tot_h2) = (tot_h1 + best_h1, tot_h2 + best_h2);
        positions.push(best_pos);
    }
    (tot_h1, tot_h2, positions)
}

/// Combine phased exonic [`CalledVariant`] counts and splice-junction `ASE` counts per gene.
#[must_use]
pub(crate) fn accumulate_combined_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    variant_calls: &[CalledVariant],
) -> Vec<(u32, u32)> {
    let n_genes = index.genes.len();
    let mut phased_blocks: BTreeMap<(u32, u32), PhasedSiteList> = BTreeMap::new();
    let mut unphased_best = vec![(0u32, 0u32, 0u32); n_genes];

    for v in variant_calls {
        if let Some((h1, h2, ps_opt)) = v.phased_h1_h2_counts()
            && let Some(g_idx) = index.lookup_pos(v.chrom_id, v.pos_0b)
        {
            if let Some(ps) = ps_opt {
                phased_blocks
                    .entry((g_idx, ps))
                    .or_default()
                    .push((v.pos_0b, h1, h2));
            } else {
                let cur = unphased_best[g_idx as usize];
                if (h1 + h2, h1.abs_diff(h2)) > (cur.1 + cur.2, cur.1.abs_diff(cur.2)) {
                    unphased_best[g_idx as usize] = (v.pos_0b, h1, h2);
                }
            }
        }
    }

    let mut var_ase: Vec<(u32, u32, Vec<u32>)> = unphased_best
        .into_iter()
        .map(|(p, h1, h2)| (h1, h2, if h1 + h2 > 0 { vec![p] } else { Vec::new() }))
        .collect();

    for ((g_idx, _ps), mut sites) in phased_blocks {
        let (h1, h2, pos_v) = sum_non_overlapping_phase_block(&mut sites);
        let cur = &var_ase[g_idx as usize];
        if (h1 + h2, h1.abs_diff(h2)) > (cur.0 + cur.1, cur.0.abs_diff(cur.1)) {
            var_ase[g_idx as usize] = (h1, h2, pos_v);
        }
    }

    var_ase
        .into_iter()
        .zip(accumulate_best_junction_ase(index, jaccard_rows))
        .map(|((v_h1, v_h2, v_pos), (j_d, j_a, j_h1, j_h2))| {
            let (vn, jn) = (v_h1 + v_h2, j_h1 + j_h2);
            if vn > 0
                && jn > 0
                && v_pos
                    .iter()
                    .all(|&p| p.abs_diff(j_d).min(p.abs_diff(j_a)) >= MIN_NON_OVERLAP_DIST_BP)
            {
                (v_h1 + j_h1, v_h2 + j_h2)
            } else if (jn, j_h1.abs_diff(j_h2)) > (vn, v_h1.abs_diff(v_h2)) {
                (j_h1, j_h2)
            } else {
                (v_h1, v_h2)
            }
        })
        .collect()
}

fn accumulate_best_junction_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
) -> Vec<(u32, u32, u32, u32)> {
    let mut by_site: BTreeMap<(u32, bool, u32), (u32, u32, u32)> = BTreeMap::new();
    for r in jaccard_rows {
        let (h1, h2) = (r.h1_alt_count, r.h2_ref_count);
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        if h1 + h2 > 0
            && let Some(g) = index.lookup_junc(cid, d, a)
        {
            for (is_acc, pos, partner) in [(false, d, a), (true, a, d)] {
                let s = by_site.entry((g, is_acc, pos)).or_insert((0, 0, partner));
                let p_ext = [s.2.max(partner), s.2.min(partner)][usize::from(is_acc)];
                *s = (s.0 + h1, s.1 + h2, p_ext);
            }
        }
    }
    let mut ase = vec![(0u32, 0u32, 0u32, 0u32); index.genes.len()];
    for ((g, _, pos), (h1, h2, partner)) in by_site {
        let cur = ase[g as usize];
        if (h1 + h2, h1.abs_diff(h2)) > (cur.2 + cur.3, cur.2.abs_diff(cur.3)) {
            ase[g as usize] = (pos.min(partner), pos.max(partner), h1, h2);
        }
    }
    ase
}

/// Identify deep-intronic cryptic / toxic pseudoexons (`15..=300 bp`) and couple them with `ASJ` and `NMD` `ASE`.
#[must_use]
pub fn detect_toxic_exons_and_nmd(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    gene_records: &[GeneQuantRecord],
) -> Vec<ToxicExonCandidate> {
    let mut by_gene: BTreeMap<u32, Vec<Fraser2JaccardRow>> = BTreeMap::new();
    let mut skip_map: FxHashMap<(u8, u32, u32), u32> = FxHashMap::default();
    for &r in jaccard_rows.iter().filter(|r| r.split_count > 0) {
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        *skip_map.entry((cid, d, a)).or_insert(0) += r.split_count;
        if let Some(g_idx) = index.lookup_junc(cid, d, a) {
            by_gene.entry(g_idx).or_default().push(r);
        }
    }
    let mut out = Vec::new();
    for (g_idx, mut juncs) in by_gene {
        juncs.sort_unstable_by_key(|r| (r.key.donor_pos(), r.key.acceptor_pos()));
        scan_gene_toxic_exon_pairs(
            (index, g_idx as usize),
            &juncs,
            &skip_map,
            gene_records,
            &mut out,
        );
    }
    out
}

fn scan_gene_toxic_exon_pairs(
    (index, g_idx): (&GeneQuantIndex, usize),
    juncs: &[Fraser2JaccardRow],
    skip_map: &FxHashMap<(u8, u32, u32), u32>,
    gene_records: &[GeneQuantRecord],
    out: &mut Vec<ToxicExonCandidate>,
) {
    let gene = &index.genes[g_idx];
    let (ase_af, ase_fdr) = gene_records
        .get(g_idx)
        .filter(|r| r.gene_id == gene.gene_id)
        .or_else(|| gene_records.iter().find(|r| r.gene_id == gene.gene_id))
        .map_or((0.5, 1.0), |r| (r.ase_alt_fraction, r.ase_padj_fdr));
    for (i, j_l) in juncs.iter().enumerate() {
        let (u_don, p_start) = (j_l.key.donor_pos(), j_l.key.acceptor_pos());
        for j_r in &juncs[i + 1..] {
            let (p_end, d_acc) = (j_r.key.donor_pos(), j_r.key.acceptor_pos());
            let pseudo_len = p_end.saturating_sub(p_start);
            if pseudo_len < MIN_PSEUDOEXON_LEN {
                continue;
            }
            if pseudo_len > MAX_PSEUDOEXON_LEN {
                break;
            }
            let skip_cnt = skip_map
                .get(&(gene.chrom_id, u_don, d_acc))
                .copied()
                .unwrap_or(0);
            if exon_overlap(&gene.union_exons, p_start, p_end) >= pseudo_len && skip_cnt == 0 {
                continue;
            }
            let is_fs = !pseudo_len.is_multiple_of(3);
            let (h1, h2) = (
                j_l.h1_alt_count + j_r.h1_alt_count,
                j_l.h2_ref_count + j_r.h2_ref_count,
            );
            let asj_h1_fraction = if h1 + h2 > 0 {
                f64::from(h1) / f64::from(h1 + h2)
            } else {
                0.5
            };
            let j_imb = (asj_h1_fraction - 0.5).abs() >= 0.20;
            let g_skew = ase_fdr < 0.05 || (ase_af - 0.5).abs() >= 0.15;
            out.push(ToxicExonCandidate {
                gene_id: gene.gene_id.clone(),
                gene_name: gene.gene_name.clone(),
                chrom_id: gene.chrom_id,
                strand: gene.strand,
                upstream_donor: u_don,
                pseudoexon_start: p_start,
                pseudoexon_end: p_end,
                downstream_acceptor: d_acc,
                pseudo_len,
                is_frameshift: is_fs,
                left_split_count: j_l.split_count,
                right_split_count: j_r.split_count,
                canonical_skip_count: skip_cnt,
                h1_alt_count: h1,
                h2_ref_count: h2,
                asj_h1_fraction,
                ase_alt_fraction: ase_af,
                ase_padj_fdr: ase_fdr,
                nmd_coupled_ase: (is_fs && (g_skew || j_imb)) || (j_imb && g_skew),
            });
        }
    }
}

/// Compare multi-sample control vs. case [`GeneQuantRecord`] cohorts for differential expression and `NMD`-`ASE`.
#[must_use]
pub fn compare_case_control_expression(
    controls: &[Vec<GeneQuantRecord>],
    cases: &[Vec<GeneQuantRecord>],
) -> Vec<DifferentialGeneCall> {
    compare_case_control_with_toxic_exons(controls, cases, &[])
}

/// Compare multi-sample control vs. case expression cohorts coupled with [`ToxicExonCandidate`] calls.
#[must_use]
pub fn compare_case_control_with_toxic_exons(
    controls: &[Vec<GeneQuantRecord>],
    cases: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
) -> Vec<DifferentialGeneCall> {
    if controls.is_empty() || cases.is_empty() {
        return Vec::new();
    }
    let mut gene_meta: Vec<(String, String, u8, SpliceStrand)> = Vec::new();
    let mut gene_idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for r in controls.iter().chain(cases.iter()).flatten() {
        if !gene_idx_map.contains_key(&r.gene_id) {
            gene_idx_map.insert(r.gene_id.clone(), gene_meta.len());
            gene_meta.push((r.gene_id.clone(), r.gene_name.clone(), r.chrom_id, r.strand));
        }
    }
    let n_genes = gene_meta.len();
    let mut ctrl_tpms = vec![vec![0.0_f64; controls.len()]; n_genes];
    let mut case_tpms = vec![vec![0.0_f64; cases.len()]; n_genes];
    let mut case_ase = vec![(0u32, 0u32, 0.5_f64, 1.0_f64); n_genes];
    accumulate_cohort_metrics(
        (controls, cases),
        &gene_idx_map,
        (&mut ctrl_tpms, &mut case_tpms),
        &mut case_ase,
    );
    let mut calls: Vec<DifferentialGeneCall> = gene_meta
        .into_iter()
        .enumerate()
        .map(|(i, m)| {
            let tox = toxic_exons.iter().any(|t| t.gene_id == m.0);
            build_single_de_call(m, &ctrl_tpms[i], &case_tpms[i], case_ase[i], tox)
        })
        .collect();
    apply_de_bh_fdr(&mut calls);
    calls
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn accumulate_cohort_metrics(
    (controls, cases): (&[Vec<GeneQuantRecord>], &[Vec<GeneQuantRecord>]),
    gene_idx_map: &FxHashMap<String, usize>,
    (ctrl_tpms, case_tpms): (&mut [Vec<f64>], &mut [Vec<f64>]),
    case_ase: &mut [(u32, u32, f64, f64)],
) {
    let n_case_f = cases.len().max(1) as f64;
    for (s_idx, sample) in controls.iter().enumerate() {
        for r in sample {
            if let Some(&g_idx) = gene_idx_map.get(&r.gene_id) {
                ctrl_tpms[g_idx][s_idx] = r.tpm;
            }
        }
    }
    for (s_idx, sample) in cases.iter().enumerate() {
        for r in sample {
            if let Some(&g_idx) = gene_idx_map.get(&r.gene_id) {
                case_tpms[g_idx][s_idx] = r.tpm;
                let entry = &mut case_ase[g_idx];
                (entry.0, entry.1) = (entry.0 + r.h1_alt_count, entry.1 + r.h2_ref_count);
                if r.h1_alt_count + r.h2_ref_count >= MIN_ASE_DEPTH {
                    if (r.ase_alt_fraction - 0.5).abs() > (entry.2 - 0.5).abs() {
                        entry.2 = r.ase_alt_fraction;
                    }
                    entry.3 = entry.3.min((r.ase_padj_fdr * n_case_f).min(1.0));
                }
            }
        }
    }
    let tested: Vec<usize> = case_ase
        .iter()
        .enumerate()
        .filter_map(|(i, &(h1, h2, _, _))| (h1 + h2 >= MIN_ASE_DEPTH).then_some(i))
        .collect();
    let p_vals: Vec<f64> = tested
        .iter()
        .map(|&i| exact_binomial_two_sided_p(case_ase[i].0, case_ase[i].0 + case_ase[i].1))
        .collect();
    for (&i, q) in tested.iter().zip(benjamini_hochberg_fdr(&p_vals)) {
        case_ase[i].3 = case_ase[i].3.min(q);
    }
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn build_single_de_call(
    (gene_id, gene_name, chrom_id, strand): (String, String, u8, SpliceStrand),
    c_tpms: &[f64],
    k_tpms: &[f64],
    (sum_h1, sum_h2, max_af, case_ase_padj_fdr): (u32, u32, f64, f64),
    has_toxic: bool,
) -> DifferentialGeneCall {
    let control_mean_tpm = c_tpms.iter().sum::<f64>() / (c_tpms.len().max(1) as f64);
    let case_mean_tpm = k_tpms.iter().sum::<f64>() / (k_tpms.len().max(1) as f64);
    let log2_fold_change = ((case_mean_tpm + 1.0) / (control_mean_tpm + 1.0)).log2();
    let (t_stat, p_value) = moderated_welch_t_test(c_tpms, k_tpms);
    let tot = sum_h1 + sum_h2;
    let pooled = [0.5, f64::from(sum_h1) / f64::from(tot.max(1))][usize::from(tot > 0)];
    let case_ase_alt_fraction = [pooled, max_af][usize::from((max_af - 0.5).abs() > 1e-6)];
    let ase_dev = (case_ase_alt_fraction - 0.5).abs();
    let has_ase = case_ase_padj_fdr < 0.05 || ase_dev >= 0.35;
    let nmd_coupled_ase = has_toxic
        || (has_ase && (log2_fold_change <= -0.20 || ase_dev >= 0.35))
        || (ase_dev >= 0.25 && log2_fold_change <= -0.35);
    DifferentialGeneCall {
        gene_id,
        gene_name,
        chrom_id,
        strand,
        control_mean_tpm,
        case_mean_tpm,
        log2_fold_change,
        t_stat,
        p_value,
        padj_fdr: 1.0,
        case_ase_alt_fraction,
        case_ase_padj_fdr,
        nmd_coupled_ase,
        is_significant_de: false,
    }
}

#[expect(clippy::cast_precision_loss, reason = "sample counts fit in f64")]
fn moderated_welch_t_test(c_tpms: &[f64], k_tpms: &[f64]) -> (f64, f64) {
    if c_tpms.iter().sum::<f64>() + k_tpms.iter().sum::<f64>() <= 1e-9 {
        return (0.0, 1.0);
    }
    let log_stats = |xs: &[f64]| {
        let n = xs.len() as f64;
        let m = xs.iter().map(|&x| (x + 1.0).log2()).sum::<f64>() / n;
        let ss: f64 = xs.iter().map(|&x| ((x + 1.0).log2() - m).powi(2)).sum();
        (n, m, (ss + 2.0 * 0.015) / ((n - 1.0).max(0.0) + 2.0))
    };
    let ((n0, m0, var0), (n1, m1, var1)) = (log_stats(c_tpms), log_stats(k_tpms));
    let (se0, se1) = (var0 / n0, var1 / n1);
    let t_stat = (m1 - m0) / (se0 + se1).sqrt().max(1e-6);
    let df_den = se0.powi(2) / (n0 - 1.0).max(1.0) + se1.powi(2) / (n1 - 1.0).max(1.0);
    let df_ws = ((se0 + se1).powi(2) / df_den.max(1e-12)).max(1.0);
    let df = [(n0 + n1 - 2.0).max(1.0), df_ws][usize::from(df_den > 1e-12)];
    (t_stat, student_t_two_sided_p(t_stat, df))
}

#[expect(clippy::cast_precision_loss, reason = "quadrature index fits in f64")]
fn student_t_two_sided_p(t_stat: f64, df: f64) -> f64 {
    let (t_abs, half_pi) = (t_stat.abs(), core::f64::consts::FRAC_PI_2);
    let theta_0 = (t_abs / df.sqrt()).atan();
    if t_abs <= 1e-12 || theta_0 >= half_pi {
        return f64::from(t_abs <= 1e-12);
    }
    let h = (half_pi - theta_0) / 64.0;
    let ln_pref = std::f64::consts::LN_2 + ln_gamma(f64::midpoint(df, 1.0))
        - 0.5 * core::f64::consts::PI.ln()
        - ln_gamma(0.5 * df);
    let integral: f64 = (0..64usize)
        .map(|i| {
            let cos_m = (theta_0 + ((i as f64) + 0.5) * h).cos().max(1e-300);
            (ln_pref + (df - 1.0) * cos_m.ln()).exp()
        })
        .sum();
    (integral * h).clamp(0.0, 1.0)
}

fn apply_de_bh_fdr(calls: &mut [DifferentialGeneCall]) {
    let tested: Vec<usize> = calls
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (c.control_mean_tpm + c.case_mean_tpm > 0.0).then_some(i))
        .collect();
    let p_vals: Vec<f64> = tested.iter().map(|&i| calls[i].p_value).collect();
    for (&idx, q) in tested.iter().zip(benjamini_hochberg_fdr(&p_vals)) {
        calls[idx].padj_fdr = q;
        calls[idx].is_significant_de = q <= 0.05 && calls[idx].log2_fold_change.abs() >= 0.50;
    }
}
