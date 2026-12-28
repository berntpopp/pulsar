//! Phase-aware exonic + junction `ASE` combiner and the unified variant-call record it reads.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::aligner::IndexedChrom;
use crate::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use crate::phasing_indel::DiscoveredRnaIndel;
use crate::quant::GeneQuantIndex;
pub use crate::quant_case_control::{
    DifferentialGeneCall, ToxicExonCandidate, compare_case_control_expression,
    compare_case_control_with_toxic_exons, detect_toxic_exons_and_nmd,
};
use crate::quant_vcf_ase::{GenePhaseCounts, SiteCounts, phase_set};
use crate::splicing::Fraser2JaccardRow;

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
            genotype: fmt_phased_gt(v.phase_set_1b, v.alt_on_hap1, v.hom_alt),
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

/// The two alleles counted at a het SNP: `((other, ALT) counts, (other, ALT) bases)`. `other` is
/// REF, or the second ALT of a `1|2` site. An unphased site with two ALTs keeps its two best
/// supported alleles, because a site-only VCF does not say which two of the three are carried.
fn het_allele_pair(
    [r, a, a2]: [u32; 3],
    (rb, ab, second): (u8, u8, Option<u8>),
    unphased: bool,
) -> ((u32, u32), (u8, u8)) {
    match second {
        Some(b2) if !unphased || r <= a.min(a2) => ((a2, a), (b2, ab)),
        Some(b2) if a < a2 => ((r, a2), (rb, b2)),
        _ => ((r, a), (rb, ab)),
    }
}

/// Convert accumulated per-site allele observations into sorted [`CalledVariant`] records.
#[must_use]
pub(crate) fn finalize_vcf_variant_calls(
    chroms: &[IndexedChrom],
    shard_maps: Vec<SiteCounts>,
) -> Vec<CalledVariant> {
    let mut merged: BTreeMap<(u8, u32), [u32; 3]> = BTreeMap::new();
    for (key, c) in shard_maps.into_iter().flatten() {
        let e = merged.entry(key).or_insert([0; 3]);
        e.iter_mut().zip(c).for_each(|(d, s)| *d += s);
    }
    (merged.into_iter())
        .filter_map(|((chrom_id, pos_0b), counts)| {
            let chr = chroms.get(usize::from(chrom_id))?;
            if chr.ungenotyped_snps.binary_search(&pos_0b).is_ok() {
                return None; // not known to be het
            }
            let p = pos_0b as usize;
            let (ref_b, raw_alt) = (*chr.ref_seq.get(p)?, chr.alt_base_at(p)?);
            let second = chr.het_second_alts.binary_search_by_key(&pos_0b, |e| e.0);
            let second = second.ok().map(|i| chr.het_second_alts[i].1);
            let unphased = chr.unphased_het_snps.binary_search(&pos_0b).is_ok();
            let bases = (ref_b, raw_alt.to_ascii_uppercase(), second);
            let ((ref_count, alt_count), (other, alt)) = het_allele_pair(counts, bases, unphased);
            if ref_count + alt_count == 0 {
                return None; // REF reads only, at a site where the sample carries no REF
            }
            let gt = match (unphased, raw_alt.is_ascii_lowercase()) {
                (true, _) => "0/1",
                (false, true) => "0|1",
                (false, false) => "1|0",
            };
            Some(CalledVariant {
                chrom_id,
                pos_0b,
                ref_allele: vec![other],
                alt_allele: vec![alt],
                ref_count,
                alt_count,
                phase_set_1b: (!unphased).then(|| phase_set(chr, pos_0b)),
                genotype: String::from(gt),
                ..CalledVariant::default()
            })
        })
        .collect()
}

/// `a` replaces `b` as a gene's ASE evidence only with more fragments. Depth carries no
/// information on the imbalance, so picking by it keeps the ASE p-value calibrated.
const fn deeper(a: (u32, u32), b: (u32, u32)) -> bool {
    a.0 + a.1 > b.0 + b.1
}

/// Haplotype `(H1, H2)` fragment counts per gene from the deepest single source, so no fragment
/// counts twice: a phase set's fragments (`fragment_ase`, each counted once per gene), a single
/// het site of `variant_calls` (unphased, or phased without fragment counts: one read can cover
/// several sites), or a splice site's haplotype-tagged junction reads.
#[must_use]
pub(crate) fn accumulate_combined_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    variant_calls: &[CalledVariant],
    fragment_ase: &GenePhaseCounts,
) -> Vec<(u32, u32)> {
    let n_genes = index.genes.len();
    let mut var_ase = vec![(0u32, 0u32); n_genes];
    let mut phased: BTreeMap<(u32, u32), (u32, u32)> = BTreeMap::new();
    for v in variant_calls {
        let Some((h1, h2, ps_opt)) = v.phased_h1_h2_counts() else {
            continue;
        };
        for g_idx in index.ase_site_genes(v.chrom_id, v.pos_0b) {
            let best = match ps_opt {
                Some(ps) => phased.entry((g_idx, ps)).or_default(),
                None => &mut var_ase[g_idx as usize],
            };
            if deeper((h1, h2), *best) {
                *best = (h1, h2);
            }
        }
    }
    for (&key, &cnt) in fragment_ase {
        let best = phased.entry(key).or_default();
        if !deeper(*best, cnt) {
            *best = cnt;
        }
    }
    // Fragment haplotype tags (junction ASE) of a gene over several phase sets mix unrelated H1/H2.
    let mut multi_ps = vec![false; n_genes];
    for ((g, _), (g2, _)) in phased.keys().zip(phased.keys().skip(1)) {
        multi_ps[*g as usize] |= g == g2;
    }
    for ((g_idx, _ps), cand) in phased {
        if !deeper(var_ase[g_idx as usize], cand) {
            var_ase[g_idx as usize] = cand;
        }
    }
    var_ase
        .into_iter()
        .zip(accumulate_best_junction_ase(index, jaccard_rows))
        .zip(multi_ps)
        .map(|((v, j), multi)| if !multi && deeper(j, v) { j } else { v })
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
            && let Some(g) = index.lookup_junc_stranded(cid, d, a, r.key.strand())
        {
            for (is_acc, pos) in [(false, d), (true, a)] {
                let s = by_site.entry((g, is_acc, pos)).or_insert((0, 0));
                *s = (s.0 + h1, s.1 + h2);
            }
        }
    }
    let mut ase = vec![(0u32, 0u32); index.genes.len()];
    for ((g, _, _), (h1, h2)) in by_site {
        if deeper((h1, h2), ase[g as usize]) {
            ase[g as usize] = (h1, h2);
        }
    }
    ase
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quant::QuantTranscript;
    use crate::splicing::{PackedJunctionKey, SpliceStrand};
    use crate::stats::student_t_two_sided_p;

    #[test]
    fn student_t_tail_matches_published_quantiles() {
        assert!(((student_t_two_sided_p(2.0, 400.0) - 0.046_176) / 0.046_176).abs() < 0.01);
        assert!(((student_t_two_sided_p(6.0, 400.0) - 4.4224e-9) / 4.4224e-9).abs() < 0.01);
    }

    #[test]
    fn junction_ase_and_toxic_exon_respect_strand_on_overlapping_antisense_genes() {
        let tx = |id: &str, strand, exons| QuantTranscript {
            transcript_id: format!("TX_{id}"),
            gene_id: id.into(),
            gene_name: id.into(),
            chrom_id: 0,
            strand,
            exons,
        };
        // Forward gene has wider flanking overlap around (1200, 5000), reverse gene is the true host.
        let index = GeneQuantIndex::build(
            1,
            &[
                tx("G_FWD", SpliceStrand::Forward, vec![(1_000, 5_300)]),
                tx(
                    "G_REV",
                    SpliceStrand::Reverse,
                    vec![(1_170, 1_200), (5_000, 5_030)],
                ),
            ],
        );
        let mk_rev = |d: u32, a: u32, sp: u32, h1: u32, h2: u32| Fraser2JaccardRow {
            key: PackedJunctionKey::new(0, d, a, SpliceStrand::Reverse)
                .unwrap_or(PackedJunctionKey(0)),
            split_count: sp,
            ambiguous_split: 0,
            h1_alt_count: h1,
            h2_ref_count: h2,
            donor_split_sum: sp,
            acceptor_split_sum: sp,
            unsplit_donor: 0,
            unsplit_acceptor: 0,
            jaccard: 1.0,
        };
        let jrows = [
            mk_rev(1_200, 3_000, 16, 15, 1),
            mk_rev(3_079, 5_000, 16, 15, 1),
            mk_rev(1_200, 5_000, 20, 2, 18),
        ];
        let ase = accumulate_best_junction_ase(&index, &jrows);
        assert_eq!(
            ase[0],
            (0, 0),
            "antisense forward gene must not receive ASE"
        );
        assert_eq!(ase[1], (17, 19), "same-strand reverse gene receives ASE");
        let toxic = detect_toxic_exons_and_nmd(&index, &jrows, &[]);
        assert_eq!(toxic.len(), 1);
        assert_eq!(toxic[0].gene_id, "G_REV");
    }
}
