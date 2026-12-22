//! Phase-aware exonic + junction `ASE` combiner and the unified variant-call record it reads.

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::IndexedChrom;
use crate::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use crate::phasing_indel::DiscoveredRnaIndel;
use crate::quant::GeneQuantIndex;
pub use crate::quant_case_control::{
    DifferentialGeneCall, ToxicExonCandidate, compare_case_control_expression,
    compare_case_control_with_toxic_exons, detect_toxic_exons_and_nmd,
};
use crate::quant_vcf_ase::phase_set;
use crate::splicing::Fraser2JaccardRow;

pub(crate) const MIN_NON_OVERLAP_DIST_BP: u32 = 300;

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
        let classification = if v.ref_allele.len() == v.alt_allele.len() {
            VariantClassification::Other
        } else {
            VariantClassification::GermlineIndel
        };
        Self {
            chrom_id: v.chrom_id,
            pos_0b: v.pos_0b,
            ref_allele: v.ref_allele.clone(),
            alt_allele: v.alt_allele.clone(),
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            classification,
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
            "0/1" | "1/0" => Some((self.alt_count, self.ref_count, None)),
            _ => None,
        }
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
                .and_then(|c| Some((*c.ref_seq.get(p)?, c.alt_base_at(p)?)))
                .unwrap_or((b'N', b'N'));
            let unphased = chroms
                .get(usize::from(chrom_id))
                .is_some_and(|c| c.unphased_het_snps.binary_search(&pos_0b).is_ok());
            let gt = ["1|0", "0|1", "0/1"]
                [usize::from(raw_alt.is_ascii_lowercase()) + 2 * usize::from(unphased)];
            CalledVariant {
                chrom_id,
                pos_0b,
                ref_allele: vec![ref_b],
                alt_allele: vec![raw_alt.to_ascii_uppercase()],
                ref_count,
                alt_count,
                phase_set_1b: chroms
                    .get(usize::from(chrom_id))
                    .filter(|_| !unphased)
                    .map(|c| phase_set(c, pos_0b)),
                genotype: String::from(gt),
                ..CalledVariant::default()
            }
        })
        .collect()
}

fn sum_non_overlapping_phase_block(sites: &mut [(u32, u32, u32)], min_dist: u32) -> (u32, u32) {
    sites.sort_unstable_by_key(|&(pos, h1, h2)| (pos, core::cmp::Reverse(h1 + h2)));
    if min_dist == u32::MAX {
        return sites
            .iter()
            .copied()
            .max_by_key(|&(pos, h1, h2)| (h1 + h2, h1.abs_diff(h2), core::cmp::Reverse(pos)))
            .map_or((0, 0), |(_, h1, h2)| (h1, h2));
    }
    let (mut tot_h1, mut tot_h2, mut idx) = (0u32, 0u32, 0usize);
    while idx < sites.len() {
        let (anchor_pos, (mut best_pos, mut best_h1, mut best_h2)) = (sites[idx].0, sites[idx]);
        idx += 1;
        while idx < sites.len() && sites[idx].0 < anchor_pos.saturating_add(min_dist) {
            let (pos, h1, h2) = sites[idx];
            if (h1 + h2, h1.abs_diff(h2)) > (best_h1 + best_h2, best_h1.abs_diff(best_h2)) {
                (best_pos, best_h1, best_h2) = (pos, h1, h2);
            }
            idx += 1;
        }
        while idx < sites.len() && sites[idx].0.saturating_sub(best_pos) < min_dist {
            idx += 1;
        }
        (tot_h1, tot_h2) = (tot_h1 + best_h1, tot_h2 + best_h2);
    }
    (tot_h1, tot_h2)
}

/// Combine phased exonic [`CalledVariant`] counts and splice-junction `ASE` counts per gene.
#[must_use]
pub(crate) fn accumulate_combined_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    variant_calls: &[CalledVariant],
) -> Vec<(u32, u32)> {
    accumulate_combined_ase_with_spacing(
        index,
        jaccard_rows,
        variant_calls,
        MIN_NON_OVERLAP_DIST_BP,
    )
}

/// Combine phased exonic [`CalledVariant`] counts and splice-junction `ASE` counts per gene
/// with configurable `min_dist_bp` spacing within a `(gene, phase_set)` block (`u32::MAX` keeps
/// one highest-depth representative site per block to prevent long-read molecule double-counting).
#[must_use]
pub(crate) fn accumulate_combined_ase_with_spacing(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    variant_calls: &[CalledVariant],
    min_dist_bp: u32,
) -> Vec<(u32, u32)> {
    let n_genes = index.genes.len();
    let mut phased_blocks: BTreeMap<(u32, u32), PhasedSiteList> = BTreeMap::new();
    let mut var_ase = vec![(0u32, 0u32); n_genes];
    let better = |a: (u32, u32), b: (u32, u32)| {
        (a.0 + a.1, a.0.abs_diff(a.1)) > (b.0 + b.1, b.0.abs_diff(b.1))
    };
    for v in variant_calls {
        let Some((h1, h2, ps_opt)) = v.phased_h1_h2_counts() else {
            continue;
        };
        for g_idx in index.ase_site_genes(v.chrom_id, v.pos_0b) {
            if let Some(ps) = ps_opt {
                phased_blocks
                    .entry((g_idx, ps))
                    .or_default()
                    .push((v.pos_0b, h1, h2));
            } else if better((h1, h2), var_ase[g_idx as usize]) {
                var_ase[g_idx as usize] = (h1, h2);
            }
        }
    }
    // Fragment haplotype tags (junction ASE) of a gene over several phase sets mix unrelated H1/H2.
    let mut multi_ps = vec![false; n_genes];
    for ((g, _), (g2, _)) in phased_blocks.keys().zip(phased_blocks.keys().skip(1)) {
        multi_ps[*g as usize] |= g == g2;
    }
    for ((g_idx, _ps), mut sites) in phased_blocks {
        let cand = sum_non_overlapping_phase_block(&mut sites, min_dist_bp);
        if better(cand, var_ase[g_idx as usize]) {
            var_ase[g_idx as usize] = cand;
        }
    }
    var_ase
        .into_iter()
        .zip(accumulate_best_junction_ase(index, jaccard_rows))
        .zip(multi_ps)
        .map(|((v, j), multi)| if !multi && better(j, v) { j } else { v })
        .collect()
}

fn accumulate_best_junction_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
) -> Vec<(u32, u32)> {
    let mut by_site: BTreeMap<(u32, bool, u32), (u32, u32)> = BTreeMap::new();
    for r in jaccard_rows {
        let (h1, h2) = (r.h1_alt_count, r.h2_ref_count);
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        if h1 + h2 > 0
            && let Some(g) = index.lookup_junc(cid, d, a)
        {
            for (is_acc, pos) in [(false, d), (true, a)] {
                let s = by_site.entry((g, is_acc, pos)).or_insert((0, 0));
                *s = (s.0 + h1, s.1 + h2);
            }
        }
    }
    let mut ase = vec![(0u32, 0u32); index.genes.len()];
    for ((g, _, _), (h1, h2)) in by_site {
        let cur = ase[g as usize];
        if (h1 + h2, h1.abs_diff(h2)) > (cur.0 + cur.1, cur.0.abs_diff(cur.1)) {
            ase[g as usize] = (h1, h2);
        }
    }
    ase
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexSnp, VariantSplicedIndex};
    use crate::quant_vcf_ase::record_vcf_snp_obs;
    use crate::splicing::{AlignedSpan, HaplotypeTag};
    use crate::stats::student_t_two_sided_p;

    #[test]
    fn student_t_quadrature_and_phase_block_representative_spacing() {
        assert!(((student_t_two_sided_p(2.0, 400.0) - 0.046_176) / 0.046_176).abs() < 0.01);
        assert!(((student_t_two_sided_p(6.0, 400.0) - 4.4224e-9) / 4.4224e-9).abs() < 0.01);
        let mut sites = [(100u32, 3u32, 2u32), (380, 50, 30), (450, 50, 30)];
        assert_eq!(
            sum_non_overlapping_phase_block(&mut sites, MIN_NON_OVERLAP_DIST_BP),
            (50, 30)
        );
        // Long-read mode (`u32::MAX`) picks a single highest-depth representative per phase block.
        let mut lr_sites = [(1_000u32, 18u32, 2u32), (2_500, 25, 5), (5_000, 19, 1)];
        assert_eq!(
            sum_non_overlapping_phase_block(&mut lr_sites, MIN_NON_OVERLAP_DIST_BP),
            (62, 8)
        );
        assert_eq!(
            sum_non_overlapping_phase_block(&mut lr_sites, u32::MAX),
            (25, 5)
        );
        let snp = |pos_0b| IndexSnp {
            chrom_id: 0,
            pos_0b,
            alt_base: b'G',
        };
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c".into(),
                seq: vec![b'A'; 32],
            }],
            &[snp(8), snp(16)],
            &[],
        );
        let (mut counts, spans) = (FxHashMap::default(), [AlignedSpan::new(0, 32, 32)]);
        assert_eq!(
            (
                record_vcf_snp_obs(&idx, 0, &spans, (1, 0), &mut counts),
                counts.is_empty()
            ),
            (HaplotypeTag::Unknown, true)
        );
    }
}
