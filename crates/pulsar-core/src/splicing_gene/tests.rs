//! Junction-to-gene assignment and gene-level `Holm`/`BY` aggregation.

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
        strand: Forward,
        exons: vec![(1_000, 1_200), (2_000, 2_200), (3_000, 3_200)],
    };
    let tx_rev = QuantTranscript {
        transcript_id: "TX2".into(),
        gene_id: "ENSG002".into(),
        gene_name: "GENE2".into(),
        chrom_id: 0,
        strand: Reverse,
        exons: vec![(10_000, 10_200), (11_000, 11_200), (12_000, 12_200)],
    };
    GeneQuantIndex::build(1, &[tx_fwd, tx_rev])
}

#[test]
fn annotate_junction_consequence_classifies_single_gene_categories_on_both_strands() {
    let idx = build_two_gene_index();
    let annotator = JunctionAnnotator::new(&idx);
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
            annotator
                .annotate(0, (d, a), SpliceStrand::Unknown)
                .consequence,
            exp
        );
    }
}

/// `(id, strand, exons)`.
type TestGene<'a> = (&'a str, SpliceStrand, &'a [(u32, u32)]);

fn index(genes: &[TestGene<'_>]) -> GeneQuantIndex {
    let txs: Vec<QuantTranscript> = genes
        .iter()
        .map(|&(id, strand, exons)| QuantTranscript {
            transcript_id: id.into(),
            gene_id: id.into(),
            gene_name: id.into(),
            chrom_id: 0,
            strand,
            exons: exons.to_vec(),
        })
        .collect();
    GeneQuantIndex::build(1, &txs)
}

/// `(gene, partner, consequence)` of a junction, an empty string for no gene.
fn hit(
    idx: &GeneQuantIndex,
    da: (u32, u32),
    strand: SpliceStrand,
) -> (String, String, SpliceConsequence) {
    let x = JunctionAnnotator::new(idx).annotate(0, da, strand);
    (
        x.gene_id.unwrap_or_default(),
        x.partner_gene_id.unwrap_or_default(),
        x.consequence,
    )
}

fn gene(id: &str) -> String {
    id.to_owned()
}

/// Audit S10a: antisense exons over both sites of an annotated intron are not a read-through.
#[test]
fn annotated_intron_wins_over_antisense_exons_at_both_sites() {
    let idx = index(&[
        ("BIG", Forward, &[(1_000, 1_200), (9_000, 9_200)]),
        ("ANTI_L", Reverse, &[(900, 1_300)]),
        ("ANTI_R", Reverse, &[(8_900, 9_300)]),
    ]);
    for strand in [Forward, SpliceStrand::Unknown, SpliceStrand::NonCanonical] {
        let got = hit(&idx, (1_200, 9_000), strand);
        assert_eq!(got, (gene("BIG"), gene(""), SpliceConsequence::Annotated));
    }
    // A minus-strand junction there does join the two minus-strand genes; ANTI_R is upstream.
    assert_eq!(
        hit(&idx, (1_200, 9_000), Reverse),
        (
            gene("ANTI_R"),
            gene("ANTI_L"),
            SpliceConsequence::ConjoinedReadThrough
        )
    );
}

#[test]
fn stranded_junction_is_never_given_to_the_other_strand() {
    let idx = index(&[
        ("GFWD", Forward, &[(1_000, 1_500), (2_500, 3_000)]),
        ("GREV", Reverse, &[(1_150, 1_210), (2_490, 2_550)]),
    ]);
    let rev = hit(&idx, (1_210, 2_490), Reverse);
    assert_eq!(rev, (gene("GREV"), gene(""), SpliceConsequence::Annotated));
    let only_minus = index(&[("M", Reverse, &[(1_000, 1_200), (2_000, 2_200)])]);
    let anti = hit(&only_minus, (1_300, 1_800), Forward);
    assert_eq!(anti, (gene(""), gene(""), SpliceConsequence::Intergenic));
}

/// Two same-strand genes overlap both sites; the one that annotates the junction gets it, although
/// the other has more exonic bases or a lower index.
#[test]
fn overlapping_same_strand_genes_are_ranked_by_annotation() {
    let idx = index(&[
        ("A", Forward, &[(500, 1_300), (1_900, 2_400)]),
        ("B", Forward, &[(1_000, 1_200), (2_000, 2_200)]),
    ]);
    let got = hit(&idx, (1_200, 2_000), Forward);
    assert_eq!(got, (gene("B"), gene(""), SpliceConsequence::Annotated));
    let got = hit(&idx, (1_200, 2_050), Forward);
    assert_eq!(got, (gene("B"), gene(""), SpliceConsequence::NovelAcceptor));
}

#[test]
fn read_through_needs_two_disjoint_genes_of_one_strand() {
    let (l, r) = (
        [(1_000, 1_200), (2_000, 2_200)],
        [(10_000, 10_200), (11_000, 11_200)],
    );
    let sites = (1_200, 11_000);
    let fwd = index(&[("L", Forward, &l), ("R", Forward, &r)]);
    let conjoined = SpliceConsequence::ConjoinedReadThrough;
    assert_eq!(hit(&fwd, sites, Forward), (gene("L"), gene("R"), conjoined));
    let rev = index(&[("L", Reverse, &l), ("R", Reverse, &r)]);
    assert_eq!(hit(&rev, sites, Reverse), (gene("R"), gene("L"), conjoined));
    let mixed = index(&[("L", Forward, &l), ("R", Reverse, &r)]);
    let got = hit(&mixed, sites, Forward);
    assert_eq!(got, (gene("L"), gene(""), SpliceConsequence::NovelAcceptor));
    // Nested in the intron of a host gene whose own sites do not match: still a read-through.
    let host: &[(u32, u32)] = &[(100, 200), (50_000, 50_100)];
    let nested = index(&[
        ("L", Forward, &l),
        ("R", Forward, &r),
        ("HOST", Forward, host),
    ]);
    assert_eq!(
        hit(&nested, sites, Forward),
        (gene("L"), gene("R"), conjoined)
    );
    // The host's own novel donor is not one: the host matches as many sites as the pair.
    let got = hit(&nested, (1_150, 50_000), Forward);
    assert_eq!(got, (gene("HOST"), gene(""), SpliceConsequence::NovelDonor));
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
            strand: Forward,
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
                if let Some(k) = PackedJunctionKey::new(0, d, a, Forward) {
                    sh.add_direct_junction_count(k, sp);
                }
                sh.add_direct_unsplit_site_count(0, d, unsp);
            }
            if s == 0 && g == 0 {
                let (d, a) = (base + 200, base + 600);
                if let Some(k) = PackedJunctionKey::new(0, d, a, Forward) {
                    sh.add_direct_junction_count(k, 90);
                }
            }
        }
        cohort.push(reduce_splice_shards([sh]));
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
        strand: Forward,
        exons: vec![(1_000, 1_200), (40_000, 40_200)],
    };
    let idx = GeneQuantIndex::build(1, &[tx]);
    let got = hit(&idx, (15_000, 20_000), SpliceStrand::Unknown);
    let deep = SpliceConsequence::DeepIntronic;
    assert_eq!(got, (gene("ENSG001"), gene(""), deep));
    let cell = |a: u32, p_value: f64, delta_jaccard: f64| Fraser2CohortOutlier {
        sample_idx: 0,
        row: Fraser2JaccardRow {
            key: PackedJunctionKey::new(0, 1_200, a, Forward).unwrap_or(PackedJunctionKey(0)),
            split_count: 20,
            ambiguous_split: 0,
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

#[test]
fn chrom_alias_map_handles_chr_prefix_mito_and_exact_precedence() {
    let chroms = vec!["chr1".into(), "2".into(), "chrM".into(), "MT".into()];
    let map = build_chrom_alias_map(&chroms);
    assert_eq!(map.get("chr1"), Some(&0));
    assert_eq!(map.get("1"), Some(&0));
    assert_eq!(map.get("2"), Some(&1));
    assert_eq!(map.get("chr2"), Some(&1));
    // Exact names take precedence over aliases when both exist.
    assert_eq!(map.get("chrM"), Some(&2));
    assert_eq!(map.get("MT"), Some(&3));
    assert_eq!(map.get("chrMT"), Some(&2));

    let bare_mt = build_chrom_alias_map(&["1".into(), "MT".into()]);
    assert_eq!(bare_mt.get("chr1"), Some(&0));
    assert_eq!(bare_mt.get("chrM"), Some(&1));
    assert_eq!(bare_mt.get("chrMT"), Some(&1));
    assert_eq!(bare_mt.get("M"), Some(&1));
}

fn mk_test_cell(chrom: u8, d: u32, a: u32, strand: SpliceStrand, p: f64) -> Fraser2CohortOutlier {
    Fraser2CohortOutlier {
        sample_idx: 0,
        row: Fraser2JaccardRow {
            key: PackedJunctionKey::new(chrom, d, a, strand).expect("key"),
            split_count: 50,
            ambiguous_split: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: 50,
            acceptor_split_sum: 50,
            unsplit_donor: 10,
            unsplit_acceptor: 10,
            jaccard: 0.8,
        },
        total_denom: 60,
        cohort_mean_jaccard: 0.1,
        delta_jaccard: 0.7,
        z_score: 8.0,
        p_value: p,
        padj_fdr: p,
    }
}

#[test]
fn gene_aggregator_labels_readthrough_up_down_and_respects_fdr_and_chrom_shuffle() {
    let tx = |id: &str, chrom_id: u8, strand: SpliceStrand, exons: &[(u32, u32)]| QuantTranscript {
        transcript_id: id.into(),
        gene_id: format!("G_{id}"),
        gene_name: id.into(),
        chrom_id,
        strand,
        exons: exons.to_vec(),
    };
    let txs_a = vec![
        tx("L", 0, Forward, &[(1_000, 1_200), (2_000, 2_200)]),
        tx("R", 0, Forward, &[(10_000, 10_200), (11_000, 11_200)]),
        tx("L2", 1, Reverse, &[(1_000, 1_200), (2_000, 2_200)]),
        tx("R2", 1, Reverse, &[(10_000, 10_200), (11_000, 11_200)]),
    ];
    let mut txs_b = txs_a.clone();
    txs_b.reverse();
    let (idx_a, idx_b) = (
        GeneQuantIndex::build(2, &txs_a),
        GeneQuantIndex::build(2, &txs_b),
    );
    let cells = [
        mk_test_cell(0, 1_200, 11_000, Forward, 1e-4),
        mk_test_cell(1, 1_200, 11_000, Reverse, 2e-3),
        mk_test_cell(0, 1_200, 2_000, Forward, 5e-2),
    ];
    let (mut agg_a, mut agg_b) = (GeneAggregator::new(&idx_a), GeneAggregator::new(&idx_b));
    let by_a = agg_a.aggregate_sample(0, &cells, 0.1, FdrMethod::By);
    let by_b = agg_b.aggregate_sample(0, &cells, 0.1, FdrMethod::By);
    assert_eq!(by_a, by_b, "GTF order independence");
    assert_eq!(agg_a.matched_junctions(), 3);
    let names: Vec<(&str, SpliceConsequence)> = by_a
        .iter()
        .map(|g| (g.gene_id.as_str(), g.consequence))
        .collect();
    assert_eq!(
        names,
        [
            ("G_L::G_R", SpliceConsequence::ConjoinedReadThrough),
            ("G_R2::G_L2", SpliceConsequence::ConjoinedReadThrough),
            ("G_L", SpliceConsequence::Annotated),
        ]
    );
    let bh = agg_a.aggregate_sample(0, &cells, 0.1, FdrMethod::Bh);
    assert!(
        by_a.iter()
            .zip(&bh)
            .all(|(y, h)| h.padjust_gene <= y.padjust_gene)
    );
    assert!(
        by_a.iter()
            .zip(&bh)
            .any(|(y, h)| h.padjust_gene < y.padjust_gene)
    );
}
