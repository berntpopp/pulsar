//! Gene ASE site options (`#370`): credit a het site to every gene with an exon over it
//! (`align.ase_overlap_all`), and turn inline-genotyper `0/1` SNV calls into unphased ASE sites
//! when no `--vcf` is given (`align.ase_from_calls`), minus RNA-editing-pattern sites (ADAR; APOBEC1 in its `WCA` context).

use crate::aligner::VariantSplicedIndex;
use crate::fmath;
use crate::quant::{BIN_SHIFT, DEFAULT_ASE_RHO, GeneQuantIndex, exon_overlap};
use crate::quant_diff::CalledVariant;
use crate::short_vcf::{GenotypeCall, ShortVcfRecord};
use crate::splicing::SpliceStrand;
use crate::stats::{beta_binomial_log_pmf, exact_beta_binomial_two_sided_p};

const ASE_GRID: usize = 25;
const ASE_MIN_SD: f64 = 0.05;
const ASE_MIN_TESTED: usize = 5;
const ASE_MIN_DEPTH: u32 = 5;
const ASE_GRID_MIN_RHO: f64 = 0.002;
const ASE_GRID_MAX_RHO: f64 = 0.50;
const ASE_ALT_MUS: [f64; 3] = [0.75, 0.85, 0.93];
const ASE_ALT_KAPPA: f64 = 25.0;
/// AIC log-likelihood penalties: 1 extra variance parameter (`sd > ASE_MIN_SD`) and 2 mixture
/// parameters (`pi > 0` + `mu_alt`) in the unified hierarchical ASE dispersion model.
const ASE_AIC_PEN_SD: f64 = 1.0;
const ASE_AIC_PEN_ALT: f64 = 2.0;

/// Empirical-Bayes dispersion model for single-sample gene ASE (`#413`): fits the unified
/// hierarchical mixture `(1 - pi) * integral BB(0.5, rho) N(ln rho | m, s^2) + pi * Alt(mu_alt)`
/// over all tested genes (`n >= 5`) by AIC-penalized grid MLE, then tests each gene with the
/// exact marginal two-sided Beta-Binomial p-value under `N(ln rho | m, s^2)`.
#[derive(Debug, Clone)]
pub(crate) struct AseDispersionModel {
    grid_rho: [f64; ASE_GRID],
    weights: [f64; ASE_GRID],
}

impl AseDispersionModel {
    #[must_use]
    pub(crate) fn fit(sites: &[(u32, u32)]) -> Self {
        let (lo, hi) = (fmath::ln(ASE_GRID_MIN_RHO), fmath::ln(ASE_GRID_MAX_RHO));
        let mut grid_ln = [0.0; ASE_GRID];
        let mut grid_rho = [0.0; ASE_GRID];
        for g in 0..ASE_GRID {
            #[expect(clippy::cast_precision_loss, reason = "small grid index")]
            let frac = g as f64 / (ASE_GRID - 1) as f64;
            grid_ln[g] = lo + (hi - lo) * frac;
            grid_rho[g] = fmath::exp(grid_ln[g]);
        }
        let expressed: Vec<(u32, u32)> = sites
            .iter()
            .filter_map(|&(h1, h2)| {
                let n = h1.saturating_add(h2);
                (n >= ASE_MIN_DEPTH).then_some((h1, n))
            })
            .collect();
        if expressed.len() < ASE_MIN_TESTED {
            let mut weights = [0.0; ASE_GRID];
            let idx = grid_rho
                .partition_point(|&r| r < DEFAULT_ASE_RHO)
                .min(ASE_GRID - 1);
            grid_rho[idx] = DEFAULT_ASE_RHO;
            weights[idx] = 1.0;
            return Self { grid_rho, weights };
        }
        let (null_ll, alt_ll) = precompute_gene_lls(&expressed, &grid_rho);
        let (mean, sd) = fit_joint_model(&null_ll, &alt_ll, &grid_ln);
        let (mut weights, mut floor_slot) = (normal_grid_weights(&grid_ln, mean, sd), None);
        for g in 0..ASE_GRID {
            if grid_rho[g] <= DEFAULT_ASE_RHO {
                grid_rho[g] = DEFAULT_ASE_RHO;
                if let Some(slot) = floor_slot {
                    weights[slot] += weights[g];
                    weights[g] = 0.0;
                } else {
                    floor_slot = Some(g);
                }
            }
        }
        Self { grid_rho, weights }
    }

    /// Return `(alt_fraction, marginal_p_value)` for a gene's `(h1, h2)` counts.
    #[must_use]
    pub(crate) fn frac_and_p(&self, h1: u32, h2: u32) -> (f64, f64) {
        let n = h1.saturating_add(h2);
        let frac = if n == 0 {
            0.5
        } else {
            f64::from(h1) / f64::from(n)
        };
        (frac, self.p_value(h1, h2))
    }

    /// Exact marginal two-sided Beta-Binomial p-value integrating over the fitted `ln rho` prior.
    #[must_use]
    pub(crate) fn p_value(&self, h1: u32, h2: u32) -> f64 {
        let n = h1.saturating_add(h2);
        if n < ASE_MIN_DEPTH {
            return 1.0;
        }
        self.weights
            .iter()
            .zip(&self.grid_rho)
            .filter(|&(&w, _)| w > 1e-9)
            .map(|(&w, &r)| w * exact_beta_binomial_two_sided_p(h1, n, 0.5, r))
            .sum::<f64>()
            .clamp(0.0, 1.0)
    }
}

fn precompute_gene_lls(
    expressed: &[(u32, u32)],
    grid_rho: &[f64; ASE_GRID],
) -> (Vec<[f64; ASE_GRID]>, [Vec<f64>; 3]) {
    let mut null_ll = Vec::with_capacity(expressed.len());
    let mut alt_ll = [
        Vec::with_capacity(expressed.len()),
        Vec::with_capacity(expressed.len()),
        Vec::with_capacity(expressed.len()),
    ];
    for &(k, n) in expressed {
        let mut row = [0.0; ASE_GRID];
        for (dst, &r) in row.iter_mut().zip(grid_rho) {
            let a = 0.5 * (1.0 - r) / r;
            *dst = beta_binomial_log_pmf(k, n, a, a);
        }
        null_ll.push(row);
        for (dst, &mu) in alt_ll.iter_mut().zip(&ASE_ALT_MUS) {
            let (a, b) = (mu * ASE_ALT_KAPPA, (1.0 - mu) * ASE_ALT_KAPPA);
            let (l1, l2) = (
                beta_binomial_log_pmf(k, n, a, b),
                beta_binomial_log_pmf(k, n, b, a),
            );
            let top = l1.max(l2);
            dst.push(top + fmath::ln(f64::midpoint(fmath::exp(l1 - top), fmath::exp(l2 - top))));
        }
    }
    (null_ll, alt_ll)
}

fn normal_grid_weights(grid_ln: &[f64; ASE_GRID], mean: f64, sd: f64) -> [f64; ASE_GRID] {
    let var = (sd * sd).max(ASE_MIN_SD * ASE_MIN_SD);
    let mut log_w = [0.0; ASE_GRID];
    let mut top = f64::NEG_INFINITY;
    for (dst, &x) in log_w.iter_mut().zip(grid_ln) {
        *dst = -0.5 * (x - mean).powi(2) / var;
        top = top.max(*dst);
    }
    let mut w = [0.0; ASE_GRID];
    let mut sum = 0.0;
    for (dst, &lw) in w.iter_mut().zip(&log_w) {
        *dst = fmath::exp(lw - top);
        sum += *dst;
    }
    for dst in &mut w {
        *dst /= sum.max(1e-300);
    }
    w
}

fn marginal_gene_ll(row: &[f64; ASE_GRID], log_w: &[f64; ASE_GRID]) -> f64 {
    let mut top = f64::NEG_INFINITY;
    let mut terms = [0.0; ASE_GRID];
    for g in 0..ASE_GRID {
        terms[g] = row[g] + log_w[g];
        top = top.max(terms[g]);
    }
    let sum: f64 = terms.iter().map(|&t| fmath::exp(t - top)).sum();
    top + fmath::ln(sum.max(1e-300))
}

fn best_mixture_ll(l0: &[f64], alt_ll: &[Vec<f64>; 3]) -> f64 {
    const PI_GRID: [f64; 6] = [0.01, 0.02, 0.05, 0.10, 0.20, 0.30];
    let mut best = f64::NEG_INFINITY;
    for &pi in &PI_GRID {
        let (ln_0, ln_1) = (fmath::ln(1.0 - pi), fmath::ln(pi));
        for al in alt_ll {
            let ll: f64 = l0
                .iter()
                .zip(al)
                .map(|(&a0, &a1)| {
                    let (t0, t1) = (a0 + ln_0, a1 + ln_1);
                    let top = t0.max(t1);
                    top + fmath::ln((fmath::exp(t0 - top) + fmath::exp(t1 - top)).max(1e-300))
                })
                .sum();
            best = best.max(ll);
        }
    }
    best
}

/// Unified penalized grid MLE of `(mean, sd, pi, mu_alt)` returning `(mean, sd)` of the null prior.
fn fit_joint_model(
    null_ll: &[[f64; ASE_GRID]],
    alt_ll: &[Vec<f64>; 3],
    grid_ln: &[f64; ASE_GRID],
) -> (f64, f64) {
    const SD_GRID: [f64; 6] = [ASE_MIN_SD, 0.25, 0.50, 0.75, 1.00, 1.30];
    let (m_lo, m_hi) = (fmath::ln(DEFAULT_ASE_RHO) - 1e-9, fmath::ln(0.25) + 1e-9);
    let mut best = (fmath::ln(DEFAULT_ASE_RHO), ASE_MIN_SD, f64::NEG_INFINITY);
    let mut l0 = vec![0.0; null_ll.len()];
    for &m in grid_ln.iter().filter(|&&x| x >= m_lo && x <= m_hi) {
        for &s in &SD_GRID {
            let w = normal_grid_weights(grid_ln, m, s);
            let mut log_w = [0.0; ASE_GRID];
            for (dst, &v) in log_w.iter_mut().zip(&w) {
                *dst = fmath::ln(v.max(1e-300));
            }
            let mut ll_null = 0.0;
            for (dst, row) in l0.iter_mut().zip(null_ll) {
                *dst = marginal_gene_ll(row, &log_w);
                ll_null += *dst;
            }
            let pen_s = if s > ASE_MIN_SD { ASE_AIC_PEN_SD } else { 0.0 };
            let ll_alt = best_mixture_ll(&l0, alt_ll) - ASE_AIC_PEN_ALT;
            let score = ll_null.max(ll_alt) - pen_s;
            if score > best.2 {
                best = (m, s, score);
            }
        }
    }
    (best.0, best.1)
}

impl GeneQuantIndex {
    /// Genes credited with a het site at `pos_0b`: [`Self::lookup_pos`]'s pick, or under
    /// `ase_overlap_all` every gene with an exon covering the site (sorted; the pick when none does).
    #[must_use]
    pub(crate) fn ase_site_genes(&self, chrom_id: u8, pos_0b: u32) -> Vec<u32> {
        let pick = self.lookup_pos(chrom_id, pos_0b);
        if !self.ase_overlap_all {
            return pick.into_iter().collect();
        }
        let mut genes: Vec<u32> = (self.bin_candidates(chrom_id, pos_0b >> BIN_SHIFT))
            .iter()
            .copied()
            .filter(|&g| exon_overlap(&self.genes[g as usize].union_exons, pos_0b, pos_0b + 1) > 0)
            .collect();
        genes.sort_unstable();
        genes.dedup();
        if genes.is_empty() {
            genes.extend(pick);
        }
        genes
    }

    /// A>G is the `+`-strand ADAR A-to-I editing signature and T>C its `-`-strand mirror; C>T / G>A
    /// is the APOBEC1 C-to-U one, but only in its preferred `WCA` context on that strand (5' A/U,
    /// 3' A; Rosenberg et al. 2011): `[AT]CA` for C>T, `TG[AT]` for G>A. Such a site is kept only
    /// when every gene credited with it lies on the other strand. Same-strand C>T outside `WCA`
    /// is kept, as it is mostly a true het (B7: 64,623 of 71,647 true same-strand C>T hets).
    // ponytail: motif-only APOBEC1 rule. APOBEC1 editing is tissue-specific (small intestine), so
    // elsewhere the dropped WCA sites are mostly true hets (HG002 LCL: 6 of 6); add a cohort/AF editing
    // model if real data needs either more editing removed or fewer hets lost.
    fn is_editing_pattern(&self, r: &ShortVcfRecord, alt: u8, seq: &[u8]) -> bool {
        let base = |p: Option<u32>| {
            p.and_then(|p| seq.get(p as usize))
                .map(u8::to_ascii_uppercase)
        };
        let (prev, next) = (base(r.pos_0b.checked_sub(1)), base(r.pos_0b.checked_add(1)));
        let (rb, ab) = (r.ref_base.to_ascii_uppercase(), alt.to_ascii_uppercase());
        // A REF that disagrees with the index gives no trustworthy context: not WCA.
        let wca = |five: Option<u8>, three: Option<u8>, c: u8| {
            base(Some(r.pos_0b)) == Some(rb)
                && matches!(five, Some(b'A' | b'T'))
                && three == Some(c)
        };
        let safe_strand = match (rb, ab) {
            (b'A', b'G') => SpliceStrand::Reverse,
            (b'T', b'C') => SpliceStrand::Forward,
            (b'C', b'T') if wca(prev, next, b'A') => SpliceStrand::Reverse,
            (b'G', b'A') if wca(next, prev, b'T') => SpliceStrand::Forward,
            _ => return false,
        };
        let genes = self.ase_site_genes(r.chrom_id, r.pos_0b);
        genes.is_empty()
            || genes
                .iter()
                .any(|&g| self.genes[g as usize].strand != safe_strand)
    }

    /// Unphased (`0/1`) ASE sites from inline-genotyper het SNV calls, `LowGQ` and editing-pattern
    /// sites dropped
    /// (`index` gives the reference context of each site).
    #[must_use]
    pub fn ase_calls_from_genotyper(
        &self,
        index: &VariantSplicedIndex,
        recs: &[ShortVcfRecord],
    ) -> Vec<CalledVariant> {
        let seq = |c: u8| {
            index
                .chroms
                .get(usize::from(c))
                .map_or(&[][..], |c| &c.ref_seq[..])
        };
        recs.iter()
            .filter(|r| {
                let second = r.second_alt.iter().flat_map(|b| b.allele.iter().copied());
                r.ref_allele.is_empty()
                    && !r.is_low_gq // perhaps homozygous
                    && !(std::iter::once(r.alt_base).chain(second))
                        .any(|alt| self.is_editing_pattern(r, alt, seq(r.chrom_id)))
            })
            .filter_map(|r| {
                // A `1/2` site compares its two ALTs.
                let (other, other_count) = match (r.gt, &r.second_alt) {
                    (GenotypeCall::Het, _) => (r.ref_base, r.ref_count),
                    (GenotypeCall::HetAlts, Some(b)) => (*b.allele.first()?, b.count),
                    _ => return None,
                };
                Some(CalledVariant {
                    chrom_id: r.chrom_id,
                    pos_0b: r.pos_0b,
                    ref_allele: vec![other],
                    alt_allele: vec![r.alt_base],
                    ref_count: other_count,
                    alt_count: r.alt_count,
                    gq: r.gq,
                    ..CalledVariant::default()
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::IndexContig;
    use crate::quant::QuantTranscript;
    use crate::quant_diff::accumulate_combined_ase;

    /// `GA` (`+`, exon `10_000..11_000`) and `GB` (`-`, exon `10_500..11_500`) share
    /// `10_500..11_000`; `GC` (`+`) lies alone at `20_000..21_000`.
    fn overlapping(all: bool) -> GeneQuantIndex {
        let tx = |id: &str, strand, exons| QuantTranscript {
            transcript_id: format!("T{id}"),
            gene_id: id.into(),
            gene_name: id.into(),
            chrom_id: 0,
            strand,
            exons,
        };
        let mut idx = GeneQuantIndex::build(
            1,
            &[
                tx("GA", SpliceStrand::Forward, vec![(10_000, 11_000)]),
                tx("GB", SpliceStrand::Reverse, vec![(10_500, 11_500)]),
                tx("GC", SpliceStrand::Forward, vec![(20_000, 21_000)]),
            ],
        );
        idx.ase_overlap_all = all;
        idx
    }

    fn het(pos_0b: u32, ref_base: u8, alt_base: u8) -> ShortVcfRecord {
        ShortVcfRecord {
            chrom_id: 0,
            pos_0b,
            ref_base,
            alt_base,
            ref_count: 4,
            alt_count: 30,
            depth: 34,
            af: 30.0 / 34.0,
            gt: GenotypeCall::Het,
            gq: 50,
            pl: [99, 0, 99],
            is_target_site: false,
            ref_allele: Vec::new(),
            alt_allele: Vec::new(),
            is_rna_edit: false,
            is_low_gq: false,
            second_alt: None,
        }
    }

    /// Default: a site in the shared exon goes to one gene; `ase_overlap_all` credits both.
    #[test]
    fn overlap_all_credits_every_gene_with_an_exon_at_the_site() {
        let call = CalledVariant {
            pos_0b: 10_700,
            ref_count: 4,
            alt_count: 30,
            ..CalledVariant::default()
        };
        let credited = |all| {
            let ase = accumulate_combined_ase(
                &overlapping(all),
                &[],
                std::slice::from_ref(&call),
                &crate::quant_vcf_ase::GenePhaseCounts::default(),
            );
            ase.iter().filter(|&&c| c == (30, 4)).count()
        };
        assert_eq!(credited(false), 1);
        assert_eq!(credited(true), 2);
        assert_eq!(overlapping(true).ase_site_genes(0, 10_200), vec![0]);
        assert_eq!(
            overlapping(true).ase_site_genes(0, 15_000),
            overlapping(false).ase_site_genes(0, 15_000)
        );
    }

    /// Reference `G` except the `(pos, base)` triplets set here: APOBEC1 contexts and their
    /// half matches around the C>T / G>A sites of the tests below.
    fn context_index() -> VariantSplicedIndex {
        let mut seq = vec![b'G'; 51_000];
        let ctx: [(usize, &[u8; 3]); 12] = [
            (20_200, b"TCA"), // GC (+): C>T in UCA, dropped
            (11_300, b"TGT"), // GB (-): G>A in TGT = ACA on `-`, dropped
            (11_310, b"ACA"), // GB (-): C>T in ACA, but on the `+` strand: kept
            (20_210, b"TGA"), // GC (+): G>A in TGA = UCA on `-`, but gene is `+`: kept
            (20_220, b"ACG"), // GC (+): C>T, 5' W but 3' G: kept
            (20_230, b"GCA"), // GC (+): C>T, 3' A but 5' G: kept
            (11_320, b"TGG"), // GB (-): G>A, 3' (= `-` 5') G: kept
            (11_330, b"CGA"), // GB (-): G>A, `-` 3' (= comp of C) G: kept
            (10_710, b"TGA"), // shared exon: dropped under overlap-all
            (30_000, b"NCA"), // no gene: N 5' flank, not WCA: kept
            (30_100, b"TGA"), // no gene: record says REF C, index says G: not WCA, kept
            (50_998, b"GGG"), // contig end handled below
        ];
        for (p, t) in ctx {
            seq[p - 1..=p + 1].copy_from_slice(t);
        }
        seq[0] = b'C';
        seq[1] = b'A';
        seq[50_999] = b'G';
        VariantSplicedIndex::build(
            &[IndexContig {
                name: "c".into(),
                seq,
            }],
            &[],
            &[],
        )
    }

    /// A>G is dropped on a `+` gene and kept on a `-` gene, T>C the reverse; C>T / G>A likewise but
    /// only in the APOBEC1 `WCA` context of that strand; all are dropped where genes of both strands
    /// (or no gene) cover the site; transversions pass.
    #[test]
    fn genotyper_calls_drop_editing_pattern_by_gene_strand() {
        let ctx = context_index();
        let kept = |all, recs: &[ShortVcfRecord]| -> Vec<u32> {
            let idx = overlapping(all);
            idx.ase_calls_from_genotyper(&ctx, recs)
                .iter()
                .map(|c| c.pos_0b)
                .collect()
        };
        let hom = ShortVcfRecord {
            gt: GenotypeCall::HomAlt,
            ..het(20_100, b'C', b'T')
        };
        let recs = [
            het(10_100, b'A', b'G'), // GA (+): editing, dropped
            het(10_101, b'T', b'C'), // GA (+): kept
            het(11_200, b'A', b'G'), // GB (-): kept
            het(11_201, b'T', b'C'), // GB (-): editing, dropped
            het(20_200, b'C', b'T'), // GC (+): APOBEC1 in UCA, dropped
            het(11_300, b'G', b'A'), // GB (-): APOBEC1 in TGT = ACA on `-`, dropped
            het(11_310, b'C', b'T'), // GB (-): ACA on the other strand: kept
            het(20_210, b'G', b'A'), // GC (+): TGA on the other strand: kept
            het(20_220, b'C', b'T'), // GC (+): ACG: kept
            het(20_230, b'C', b'T'), // GC (+): GCA: kept
            het(11_320, b'G', b'A'), // GB (-): TGG: kept
            het(11_330, b'G', b'A'), // GB (-): CGA: kept
            het(20_208, b'C', b'G'), // transversion, not an editing pattern: kept
            het(50_000, b'T', b'C'), // no gene, strand unknown: dropped
            hom,
        ];
        assert_eq!(
            kept(false, &recs),
            vec![
                10_101, 11_200, 11_310, 20_210, 20_220, 20_230, 11_320, 11_330, 20_208
            ]
        );
        // Shared exon: under overlap-all both strands cover it, so every pattern is dropped.
        let shared = [
            het(10_700, b'A', b'G'),
            het(10_701, b'T', b'C'),
            het(10_702, b'G', b'A'),
            het(10_710, b'G', b'A'),
        ];
        assert_eq!(kept(true, &shared), vec![10_702]);
        let calls = overlapping(false).ase_calls_from_genotyper(&ctx, &recs[1..2]);
        assert_eq!(calls[0].phased_h1_h2_counts(), Some((30, 4, None)));
        assert_eq!((calls[0].genotype.as_str(), calls[0].gq), ("0/1", 50));
    }

    /// Q3: a `1/2` call is ASE evidence of ALT1 against ALT2, unless either may be an edit.
    #[test]
    fn compound_het_call_compares_its_two_alts() {
        let tri = |ref_base, alt_base, second: u8| ShortVcfRecord {
            gt: GenotypeCall::HetAlts,
            ref_count: 0,
            alt_count: 30,
            second_alt: Some(Box::new(crate::short_vcf::SecondAlt {
                allele: vec![second],
                count: 12,
                af: 0.0,
                pl: [0; 3],
            })),
            ..het(10_101, ref_base, alt_base)
        };
        let run = |r| overlapping(false).ase_calls_from_genotyper(&context_index(), &[r]);
        let calls = run(tri(b'C', b'A', b'G'));
        assert_eq!(calls[0].phased_h1_h2_counts(), Some((30, 12, None)));
        assert_eq!(calls[0].ref_allele, b"G");
        assert_eq!(run(tri(b'A', b'C', b'G')).len(), 0); // A>G on a + gene
        // An uncertain genotype may be homozygous: no ASE evidence.
        let unsure = ShortVcfRecord {
            is_low_gq: true,
            ..tri(b'C', b'A', b'G')
        };
        assert_eq!(run(unsure).len(), 0);
    }

    /// No gene covers these sites, so a WCA match would drop them: contig start / end (no flank),
    /// an `N` flank and a REF that disagrees with the index never count as the APOBEC1 context.
    #[test]
    fn apobec_context_needs_both_flanks_and_the_indexed_ref() {
        let ctx = context_index();
        let recs = [
            het(0, b'C', b'T'),      // pos 0: no 5' flank
            het(50_999, b'G', b'A'), // contig end: no `-` 5' flank
            het(30_000, b'C', b'T'), // NCA
            het(30_100, b'C', b'T'), // index has TGA, record says C
            het(20_200, b'C', b'T'), // control: GC (+) UCA, dropped
        ];
        let kept: Vec<u32> = (overlapping(false)
            .ase_calls_from_genotyper(&ctx, &recs)
            .iter())
        .map(|c| c.pos_0b)
        .collect();
        assert_eq!(kept, vec![0, 50_999, 30_000, 30_100]);
    }

    /// Both options off (default) are absent from the canonical TOML and provenance JSON, so
    /// default runs keep their config hash; on, they round-trip.
    #[test]
    fn ase_options_default_is_invisible_and_round_trips() {
        use crate::config::PulsarConfig;
        let def = PulsarConfig::default();
        let json = serde_json::to_string(&def).unwrap_or_default();
        assert!(!def.to_toml_string().contains("ase_") && !json.contains("ase_"));
        let mut on = PulsarConfig::default();
        let toml = "[align]\nase_overlap_all = true\nase_from_calls = true\n";
        assert!(on.apply_toml_str(toml).is_ok());
        let mut back = PulsarConfig::default();
        assert!(back.apply_toml_str(&on.to_toml_string()).is_ok());
        assert!(back.align.ase_overlap_all && back.align.ase_from_calls);
    }

    fn polya_mu(rng: &mut rand_chacha::ChaCha8Rng, n: u32, mu: f64, rho: f64) -> (u32, u32) {
        use rand::Rng as _;
        let t = (1.0 - rho) / rho;
        let (mut w, mut tot, mut h1) = (mu * t, t, 0u32);
        for _ in 0..n {
            if rng.r#gen::<f64>() * tot < w {
                w += 1.0;
                h1 += 1;
            }
            tot += 1.0;
        }
        (h1, n - h1)
    }

    #[expect(clippy::cast_precision_loss, reason = "test counts fit in f64")]
    fn eval_ase_regime(sites: &[(u32, u32)], truth: &[bool]) -> (f64, f64, usize) {
        let model = AseDispersionModel::fit(sites);
        let p: Vec<f64> = sites.iter().map(|&(a, b)| model.p_value(a, b)).collect();
        let q = crate::stats::benjamini_hochberg_fdr(&p);
        let (mut tp, mut fp, mut pos) = (0usize, 0usize, 0usize);
        for (&qv, &tr) in q.iter().zip(truth) {
            pos += usize::from(tr);
            if qv <= 0.05 {
                tp += usize::from(tr);
                fp += usize::from(!tr);
            }
        }
        let power = if pos > 0 { tp as f64 / pos as f64 } else { 0.0 };
        let fdr = if tp + fp > 0 {
            fp as f64 / (tp + fp) as f64
        } else {
            0.0
        };
        (power, fdr, fp)
    }

    #[test]
    fn ase_dispersion_model_recovers_power_with_many_imbalanced_genes() {
        use rand::SeedableRng as _;
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(413);
        let (mut s1, mut t1) = (Vec::new(), Vec::new());
        for i in 0..500 {
            let imb = i < 100;
            s1.push(polya_mu(&mut rng, 100, if imb { 0.78 } else { 0.5 }, 0.01));
            t1.push(imb);
        }
        let r1 = eval_ase_regime(&s1, &t1);
        assert!(r1.0 >= 0.70 && r1.1 <= 0.08, "S1 20%-imb: {r1:?}");

        let (mut s_adv6, mut t_adv6) = (Vec::new(), Vec::new());
        for i in 0..20 {
            let imb = i < 4;
            s_adv6.push(polya_mu(&mut rng, 700, if imb { 0.80 } else { 0.5 }, 0.005));
            t_adv6.push(imb);
        }
        let r_adv6 = eval_ase_regime(&s_adv6, &t_adv6);
        assert!(r_adv6.0 >= 1.0 && r_adv6.2 == 0, "20g 20%-imb: {r_adv6:?}");

        let (mut pwr_sum, mut fdr_sum) = (0.0, 0.0);
        for _ in 0..3 {
            let (mut s_c2, mut t_c2) = (Vec::new(), Vec::new());
            for i in 0..1_000 {
                let imb = i < 20;
                s_c2.push(polya_mu(&mut rng, 100, if imb { 0.82 } else { 0.5 }, 0.01));
                t_c2.push(imb);
            }
            let r_c2 = eval_ase_regime(&s_c2, &t_c2);
            pwr_sum += r_c2.0;
            fdr_sum += r_c2.1;
        }
        let (pwr_c2, fdr_c2) = (pwr_sum / 3.0, fdr_sum / 3.0);
        assert!(
            pwr_c2 >= 0.70 && fdr_c2 <= 0.08,
            "Const2 2%-imb mean over 3 seeds: pwr={pwr_c2:.3} fdr={fdr_c2:.3}"
        );
    }

    #[test]
    fn ase_dispersion_model_controls_fdr_under_variable_rho_and_shallow_depth() {
        use rand::{Rng as _, SeedableRng as _};
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(414);
        let mut s2a = Vec::new();
        for _ in 0..1_000 {
            let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.r#gen());
            let z = (-2.0 * fmath::ln(u)).sqrt() * fmath::cos(core::f64::consts::TAU * v);
            let r = (0.02 * fmath::exp(z)).clamp(1e-5, 0.4);
            s2a.push(polya_mu(&mut rng, 100, 0.5, r));
        }
        let r2a = eval_ase_regime(&s2a, &[false; 1_000]);
        assert_eq!(r2a.2, 0, "S2a variable-rho 0%-imb FPs: {r2a:?}");

        let mut s2b = s2a;
        let mut t2b = vec![false; 1_000];
        for i in 0..20 {
            s2b[i] = polya_mu(&mut rng, 100, 0.90, 0.02);
            t2b[i] = true;
        }
        let r2b = eval_ase_regime(&s2b, &t2b);
        assert!(r2b.1 <= 0.05, "S2b variable-rho 2%-imb FDR: {r2b:?}");

        let s3: Vec<_> = (0..200)
            .map(|_| polya_mu(&mut rng, 10, 0.5, 0.08))
            .collect();
        let r3 = eval_ase_regime(&s3, &[false; 200]);
        assert_eq!(r3.2, 0, "S3 shallow null FPs: {r3:?}");
    }
}
