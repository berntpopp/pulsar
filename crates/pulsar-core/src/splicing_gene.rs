//! `FRASER 2.0` Hierarchical Gene-Level `Holm-FWER` / `BY-FDR` (`padjustGene`)
//! & Annotated Splice Consequence Classifier (`Annotated`, `ExonSkip`, `NovelDonor`,
//! `NovelAcceptor`, `DeepIntronic`, `ConjoinedReadThrough`, `Intergenic`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::quant::GeneQuantIndex;
use crate::splicing::{
    Fraser2CohortOutlier, Fraser2Config, Fraser2JaccardRow, Fraser2OutlierConfig,
    ReducedSpliceTensor, SpliceStrand, evaluate_cohort_rows_tested_junctions,
    evaluate_cohort_tested_junctions,
};
use crate::stats::{benjamini_yekutieli_fdr, gene_holm_min_p};

/// Functional transcriptomic consequence of an observed splice junction `[d, a)`.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SpliceConsequence {
    /// Exact match to a known reference intron `(d, a)`.
    Annotated,
    /// Both `d` and `a` are known splice sites of the gene, but `(d, a)` is unannotated (`ExonSkip`).
    ExonSkip,
    /// Novel 5' splice donor paired with an annotated 3' splice acceptor.
    NovelDonor,
    /// Annotated 5' splice donor paired with a novel 3' splice acceptor.
    NovelAcceptor,
    /// Neither `d` nor `a` is an annotated splice boundary within the containing gene.
    DeepIntronic,
    /// Donor `d` and acceptor `a` belong to two distinct non-overlapping genes (`g_d != g_a`).
    ConjoinedReadThrough,
    /// Junction does not map to any annotated gene locus.
    Intergenic,
}

/// Gene assignment and [`SpliceConsequence`] annotation for a splice junction `[d, a)`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionGeneAnnotation {
    pub gene_id: Option<String>,
    pub gene_name: Option<String>,
    pub partner_gene_id: Option<String>,
    pub consequence: SpliceConsequence,
}

/// `FRASER 2.0` gene-level aberrant splicing outlier call (`Holm-FWER` within gene + `BY-FDR` across genes).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2GeneOutlier {
    pub sample_idx: usize,
    pub gene_id: String,
    pub gene_name: String,
    pub partner_gene_id: Option<String>,
    pub lead_junction: Fraser2CohortOutlier,
    pub consequence: SpliceConsequence,
    pub num_tested_junctions: usize,
    pub p_gene_holm: f64,
    pub padjust_gene: f64,
}

/// Classify the functional [`SpliceConsequence`] of a 0-based half-open intron `[d, a)` against `index`.
#[must_use]
pub fn annotate_junction_consequence(
    chrom_id: u8,
    d: u32,
    a: u32,
    index: &GeneQuantIndex,
) -> JunctionGeneAnnotation {
    annotate_junction_consequence_stranded(chrom_id, d, a, SpliceStrand::Unknown, index)
}

/// Classify the functional [`SpliceConsequence`] of a stranded 0-based half-open intron `[d, a)`.
#[must_use]
pub fn annotate_junction_consequence_stranded(
    chrom_id: u8,
    d: u32,
    a: u32,
    strand: SpliceStrand,
    index: &GeneQuantIndex,
) -> JunctionGeneAnnotation {
    let Some((g_idx, partner_idx, consequence)) =
        classify_junction_gene_idx(chrom_id, d, a, strand, index)
    else {
        return JunctionGeneAnnotation {
            gene_id: None,
            gene_name: None,
            partner_gene_id: None,
            consequence: SpliceConsequence::Intergenic,
        };
    };
    let g = &index.genes[g_idx as usize];
    JunctionGeneAnnotation {
        gene_id: Some(g.gene_id.clone()),
        gene_name: Some(g.gene_name.clone()),
        partner_gene_id: partner_idx.map(|p| index.genes[p as usize].gene_id.clone()),
        consequence,
    }
}

fn classify_junction_gene_idx(
    chrom_id: u8,
    d: u32,
    a: u32,
    strand: SpliceStrand,
    index: &GeneQuantIndex,
) -> Option<(u32, Option<u32>, SpliceConsequence)> {
    if let (Some(idx_d), Some(idx_a)) = (
        index.lookup_pos(chrom_id, d.saturating_sub(1)),
        index.lookup_pos(chrom_id, a),
    ) && idx_d != idx_a
    {
        let (g_d, g_a) = (&index.genes[idx_d as usize], &index.genes[idx_a as usize]);
        if g_d.end <= g_a.start || g_a.end <= g_d.start {
            return Some((idx_d, Some(idx_a), SpliceConsequence::ConjoinedReadThrough));
        }
    }
    let g_idx = index.lookup_junc_stranded(chrom_id, d, a, strand)?;
    let g = &index.genes[g_idx as usize];
    let consequence = if g.annotated_junctions.binary_search(&(d, a)).is_ok() {
        SpliceConsequence::Annotated
    } else {
        let has_d = g.annotated_donors.binary_search(&d).is_ok();
        let has_a = g.annotated_acceptors.binary_search(&a).is_ok();
        let rev = g.strand == SpliceStrand::Reverse;
        match (has_d, has_a, rev) {
            (true, true, _) => SpliceConsequence::ExonSkip,
            (true, false, false) | (false, true, true) => SpliceConsequence::NovelAcceptor,
            (false, true, false) | (true, false, true) => SpliceConsequence::NovelDonor,
            (false, false, _) => SpliceConsequence::DeepIntronic,
        }
    };
    Some((g_idx, None, consequence))
}

/// Call `FRASER 2.0` hierarchical gene-level splicing outliers (`padjustGene`) across a [`ReducedSpliceTensor`] cohort.
#[must_use]
pub fn call_fraser2_gene_outliers(
    cohort: &[ReducedSpliceTensor],
    index: &GeneQuantIndex,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2GeneOutlier> {
    let tested = evaluate_cohort_tested_junctions(cohort, cfg);
    aggregate_tested_junctions_to_genes(&tested, index, cfg)
}

/// Call `FRASER 2.0` hierarchical gene-level splicing outliers directly from [`Fraser2JaccardRow`] tables.
#[must_use]
pub fn call_fraser2_gene_outliers_from_rows(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    index: &GeneQuantIndex,
    cfg: &Fraser2Config,
) -> Vec<Fraser2GeneOutlier> {
    let tested = evaluate_cohort_rows_tested_junctions(cohort_rows, cfg);
    aggregate_tested_junctions_to_genes(&tested, index, cfg)
}

type GeneLeadGroup = (Option<u32>, SpliceConsequence, Fraser2CohortOutlier, usize);

fn group_tested_junctions_by_sample_gene(
    tested: &[Fraser2CohortOutlier],
    index: &GeneQuantIndex,
    min_delta: f64,
) -> BTreeMap<usize, Vec<Fraser2GeneOutlier>> {
    let mut by_sample_gene: BTreeMap<(usize, u32), GeneLeadGroup> = BTreeMap::new();
    let mut ann_cache = rustc_hash::FxHashMap::default();
    for &call in tested {
        let k = call.row.key;
        let Some((g_idx, partner_idx, consequence)) = *ann_cache.entry(k).or_insert_with(|| {
            classify_junction_gene_idx(
                k.chrom_id(),
                k.donor_pos(),
                k.acceptor_pos(),
                k.strand(),
                index,
            )
        }) else {
            continue;
        };
        let entry = by_sample_gene.entry((call.sample_idx, g_idx)).or_insert((
            partner_idx,
            consequence,
            call,
            0,
        ));
        entry.3 += 1;
        if is_better_lead(&call, &entry.2, min_delta) {
            (entry.0, entry.1, entry.2) = (partner_idx, consequence, call);
        }
    }
    let mut by_sample: BTreeMap<usize, Vec<Fraser2GeneOutlier>> = BTreeMap::new();
    for ((sample_idx, g_idx), (partner_idx, consequence, lead_junction, k_junc)) in by_sample_gene {
        let g = &index.genes[g_idx as usize];
        let p_gene_holm = gene_holm_min_p(lead_junction.p_value, k_junc);
        by_sample
            .entry(sample_idx)
            .or_default()
            .push(Fraser2GeneOutlier {
                sample_idx,
                gene_id: g.gene_id.clone(),
                gene_name: g.gene_name.clone(),
                partner_gene_id: partner_idx.map(|p| index.genes[p as usize].gene_id.clone()),
                lead_junction,
                consequence,
                num_tested_junctions: k_junc,
                p_gene_holm,
                padjust_gene: 1.0,
            });
    }
    by_sample
}

fn aggregate_tested_junctions_to_genes(
    tested: &[Fraser2CohortOutlier],
    index: &GeneQuantIndex,
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2GeneOutlier> {
    let by_sample = group_tested_junctions_by_sample_gene(tested, index, cfg.min_delta_jaccard);
    let mut out = Vec::new();
    for (_s, mut genes) in by_sample {
        let p_vals: Vec<f64> = genes.iter().map(|g| g.p_gene_holm).collect();
        for (g, q) in genes.iter_mut().zip(benjamini_yekutieli_fdr(&p_vals)) {
            g.padjust_gene = q;
        }
        out.extend(genes.into_iter().filter(|g| {
            g.padjust_gene <= cfg.max_fdr
                && g.lead_junction.delta_jaccard.abs() >= cfg.min_delta_jaccard
        }));
    }
    out.sort_by(|a, b| {
        a.padjust_gene
            .total_cmp(&b.padjust_gene)
            .then_with(|| a.lead_junction.p_value.total_cmp(&b.lead_junction.p_value))
            .then_with(|| (a.sample_idx, &a.gene_id).cmp(&(b.sample_idx, &b.gene_id)))
    });
    out
}

/// Lead = effect-size-passing junction first (else the gene is dropped by the `min_delta` filter
/// although it has a passing outlier), then smallest `p`; `k_junc` still counts every junction.
#[inline]
fn is_better_lead(cand: &Fraser2CohortOutlier, cur: &Fraser2CohortOutlier, min_delta: f64) -> bool {
    let weak = |c: &Fraser2CohortOutlier| c.delta_jaccard.abs() < min_delta;
    weak(cand)
        .cmp(&weak(cur))
        .then_with(|| cand.p_value.total_cmp(&cur.p_value))
        .then_with(|| cur.delta_jaccard.abs().total_cmp(&cand.delta_jaccard.abs()))
        .then_with(|| cand.row.key.cmp(&cur.row.key))
        .is_lt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quant::QuantTranscript;
    use crate::splicing::{
        PackedJunctionKey, SpliceTensorConfig, SpliceTensorShard, reduce_splice_shards,
    };

    fn build_two_gene_index() -> GeneQuantIndex {
        let tx_fwd = QuantTranscript {
            transcript_id: "TX1".into(),
            gene_id: "ENSG001".into(),
            gene_name: "GENE1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(1_000, 1_200), (2_000, 2_200), (3_000, 3_200)],
        };
        let tx_rev = QuantTranscript {
            transcript_id: "TX2".into(),
            gene_id: "ENSG002".into(),
            gene_name: "GENE2".into(),
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: vec![(10_000, 10_200), (11_000, 11_200), (12_000, 12_200)],
        };
        GeneQuantIndex::build(1, &[tx_fwd, tx_rev])
    }

    #[test]
    fn annotate_junction_consequence_classifies_all_seven_categories_and_strands() {
        let idx = build_two_gene_index();
        for (d, a, exp) in [
            (1_200, 2_000, SpliceConsequence::Annotated),
            (1_200, 3_000, SpliceConsequence::ExonSkip),
            (1_200, 1_800, SpliceConsequence::NovelAcceptor),
            (1_400, 2_000, SpliceConsequence::NovelDonor),
            (1_400, 1_800, SpliceConsequence::DeepIntronic),
            (10_200, 10_800, SpliceConsequence::NovelDonor),
            (10_400, 11_000, SpliceConsequence::NovelAcceptor),
            (50_000, 51_000, SpliceConsequence::Intergenic),
        ] {
            assert_eq!(
                annotate_junction_consequence(0, d, a, &idx).consequence,
                exp
            );
        }
        let rt = annotate_junction_consequence(0, 3_200, 10_000, &idx);
        assert_eq!(
            (rt.consequence, rt.partner_gene_id.as_deref()),
            (SpliceConsequence::ConjoinedReadThrough, Some("ENSG002"))
        );
        let mk_tx = |id: &str, st, exons| QuantTranscript {
            transcript_id: id.into(),
            gene_id: id.into(),
            gene_name: id.into(),
            chrom_id: 0,
            strand: st,
            exons,
        };
        let anti_idx = GeneQuantIndex::build(
            1,
            &[
                mk_tx(
                    "GFWD",
                    SpliceStrand::Forward,
                    vec![(1_000, 1_500), (2_500, 3_000)],
                ),
                mk_tx(
                    "GREV",
                    SpliceStrand::Reverse,
                    vec![(1_150, 1_210), (2_490, 2_550)],
                ),
            ],
        );
        let rev_ann = annotate_junction_consequence_stranded(
            0,
            1_210,
            2_490,
            SpliceStrand::Reverse,
            &anti_idx,
        );
        assert_eq!(
            (rev_ann.gene_id.as_deref(), rev_ann.consequence),
            (Some("GREV"), SpliceConsequence::Annotated)
        );
    }

    #[test]
    fn fraser2_hierarchical_gene_holm_and_by_fdr_recovers_multi_intron_gene_outlier() {
        let mut txs = Vec::new();
        for g in 0..8u32 {
            let base = (g + 1) * 20_000;
            let exons: Vec<(u32, u32)> = (0..5u32)
                .map(|e| (base + e * 1_000, base + e * 1_000 + 200))
                .collect();
            txs.push(QuantTranscript {
                transcript_id: format!("T{g}"),
                gene_id: format!("ENSG{g:03}"),
                gene_name: format!("G{g}"),
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons,
            });
        }
        let idx = GeneQuantIndex::build(1, &txs);
        let mut cohort = Vec::new();
        for s in 0..10usize {
            let mut sh = SpliceTensorShard::new(SpliceTensorConfig::default());
            for g in 0..8u32 {
                let base = (g + 1) * 20_000;
                for e in 0..4u32 {
                    let (d, a) = (base + e * 1_000 + 200, base + (e + 1) * 1_000);
                    let is_drop = s == 0 && g == 0 && e == 0;
                    let (sp, unsp) = [(95, 5), (5, 95)][usize::from(is_drop)];
                    if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
                        sh.add_direct_junction_count(k, sp);
                    }
                    sh.add_direct_unsplit_site_count(0, d, unsp);
                }
                if s == 0 && g == 0 {
                    let (d, a) = (base + 200, base + 600);
                    if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
                        sh.add_direct_junction_count(k, 90);
                    }
                }
            }
            cohort.push(reduce_splice_shards(&[sh]));
        }
        let cfg = Fraser2OutlierConfig::default();
        let gene_outliers = call_fraser2_gene_outliers(&cohort, &idx, &cfg);
        assert_eq!(gene_outliers.len(), 1);
        assert_eq!(
            (
                gene_outliers[0].sample_idx,
                gene_outliers[0].gene_id.as_str()
            ),
            (0, "ENSG000")
        );
        assert!(gene_outliers[0].num_tested_junctions >= 4);
        assert!(gene_outliers[0].padjust_gene < 1e-6);
    }

    /// `#358`: both splice sites > 1 KiB inside an intron still map to the gene (`DeepIntronic`),
    /// and a sub-`min_delta_jaccard` junction with smaller `p` does not mask the gene's outlier.
    #[test]
    fn deep_intronic_gene_span_fallback_and_effect_size_aware_lead() {
        let tx = QuantTranscript {
            transcript_id: "T1".into(),
            gene_id: "ENSG001".into(),
            gene_name: "GENE1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(1_000, 1_200), (40_000, 40_200)],
        };
        let idx = GeneQuantIndex::build(1, &[tx]);
        let ann = annotate_junction_consequence(0, 15_000, 20_000, &idx);
        assert_eq!(
            (ann.gene_id.as_deref(), ann.consequence),
            (Some("ENSG001"), SpliceConsequence::DeepIntronic)
        );
        let cell = |a: u32, p_value: f64, delta_jaccard: f64| Fraser2CohortOutlier {
            sample_idx: 0,
            row: Fraser2JaccardRow {
                key: PackedJunctionKey::new(0, 1_200, a, SpliceStrand::Forward)
                    .unwrap_or(PackedJunctionKey(0)),
                split_count: 20,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: 20,
                acceptor_split_sum: 20,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: 0.5,
            },
            total_denom: 100,
            cohort_mean_jaccard: 0.5,
            delta_jaccard,
            z_score: 6.0,
            p_value,
            padj_fdr: 1.0,
        };
        let tested = [cell(40_000, 1e-40, -0.04), cell(15_000, 1e-20, 0.45)];
        let calls =
            aggregate_tested_junctions_to_genes(&tested, &idx, &Fraser2OutlierConfig::default());
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].lead_junction.row.key.acceptor_pos(), 15_000);
        assert_eq!(calls[0].num_tested_junctions, 2);
    }
}
