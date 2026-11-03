use pulsar_core::aligner::{AlignBatchSummary, FragmentLocus};
use pulsar_core::quant::{
    CalledVariant, GeneQuantIndex, GeneQuantRecord, QuantTranscript, VariantClassification,
    compare_case_control_expression, detect_toxic_exons_and_nmd,
};
use pulsar_core::splicing::{
    Fraser2JaccardRow, OutriggerEventSummary, PackedJunctionKey, SpliceStrand,
};

fn mk_tx(id: &str, name: &str, strand: SpliceStrand, exons: Vec<(u32, u32)>) -> QuantTranscript {
    QuantTranscript {
        transcript_id: format!("TX_{name}"),
        gene_id: id.into(),
        gene_name: name.into(),
        chrom_id: 0,
        strand,
        exons,
    }
}

fn mk_var(
    pos_0b: u32,
    (ref_count, alt_count): (u32, u32),
    classification: VariantClassification,
    genotype: &str,
    phase_set_1b: Option<u32>,
) -> CalledVariant {
    CalledVariant {
        chrom_id: 0,
        pos_0b,
        ref_allele: vec![b'A'],
        alt_allele: vec![b'G'],
        ref_count,
        alt_count,
        classification,
        genotype: genotype.into(),
        phase_set_1b,
        gq: 60,
    }
}

fn mk_loc(start: u32, end: u32, edit_distance: u8) -> FragmentLocus {
    FragmentLocus {
        chrom_id: 0,
        start,
        end,
        edit_distance,
        is_spliced: false,
    }
}

fn mk_jrow(
    (d, a): (u32, u32),
    (split_count, h1, h2): (u32, u32, u32),
    (d_sum, a_sum): (u32, u32),
    jaccard: f64,
) -> Fraser2JaccardRow {
    let key =
        PackedJunctionKey::new(0, d, a, SpliceStrand::Forward).unwrap_or(PackedJunctionKey(0));
    Fraser2JaccardRow {
        key,
        split_count,
        h1_alt_count: h1,
        h2_ref_count: h2,
        donor_split_sum: d_sum,
        acceptor_split_sum: a_sum,
        unsplit_donor: 0,
        unsplit_acceptor: 0,
        jaccard,
    }
}

fn build_exonic_ase_fixture() -> (GeneQuantIndex, AlignBatchSummary) {
    let fwd = SpliceStrand::Forward;
    let rev = SpliceStrand::Reverse;
    let txs = [
        mk_tx("ENSG_MONO", "MONO1", fwd, vec![(1_000, 3_000)]),
        mk_tx("ENSG_INDEL", "INDEL1", rev, vec![(5_000, 6_500)]),
        mk_tx("ENSG_BAL", "BAL1", fwd, vec![(9_000, 10_500)]),
    ];
    let qidx = GeneQuantIndex::build(1, &txs);
    let snp = VariantClassification::GermlineSnp;
    let indel = VariantClassification::GermlineIndel;
    let edit = VariantClassification::RnaEditAtoI;
    let variant_calls = vec![
        mk_var(1_100, (1, 29), snp, "1|0", Some(100)),
        mk_var(1_150, (1, 14), snp, "1|0", Some(100)),
        mk_var(1_600, (20, 0), snp, "0|1", Some(100)),
        mk_var(2_200, (5, 45), edit, "0/1", None),
        mk_var(5_200, (28, 2), indel, "1|0", Some(200)),
        mk_var(9_400, (15, 15), snp, "0/1", None),
    ];
    let loci = vec![
        Some(mk_loc(1_050, 1_250, 1)),
        Some(mk_loc(5_100, 5_300, 3)),
        Some(mk_loc(9_300, 9_500, 1)),
    ];
    let summary = AlignBatchSummary {
        total_fragments: 3,
        mapped_fragments: 3,
        loci,
        variant_calls,
        ..AlignBatchSummary::default()
    };
    (qidx, summary)
}

#[test]
fn exonic_phased_snp_and_indel_ase_and_monoallelic_without_junction_counts() {
    let (qidx, summary) = build_exonic_ase_fixture();
    assert_eq!(qidx.lookup_pos(0, 1_100), Some(0));
    assert_eq!(qidx.lookup_pos(0, 5_200), Some(1));
    assert_eq!(qidx.lookup_pos(0, 9_400), Some(2));

    let recs = qidx.quantify_batch(&summary);
    assert_eq!(recs.len(), 3);
    assert_eq!((recs[0].h1_alt_count, recs[0].h2_ref_count), (49, 1));
    assert!((recs[0].ase_alt_fraction - 0.98).abs() < 1e-9 && recs[0].ase_padj_fdr < 1e-6);
    assert_eq!((recs[1].h1_alt_count, recs[1].h2_ref_count), (2, 28));
    assert!((recs[1].ase_alt_fraction - (2.0 / 30.0)).abs() < 1e-9 && recs[1].ase_padj_fdr < 1e-4);
    assert_eq!((recs[2].h1_alt_count, recs[2].h2_ref_count), (15, 15));
    assert!((recs[2].ase_alt_fraction - 0.50).abs() < 1e-9);
    assert!((recs[2].ase_padj_fdr - 1.0).abs() < 1e-9);
}

#[test]
fn detect_toxic_exons_and_nmd_recovers_79bp_frameshift_cryptic_pseudoexon() {
    let exons = vec![(1_000, 1_200), (5_000, 5_300)];
    let tx = mk_tx("ENSG_TIMMDC1", "TIMMDC1", SpliceStrand::Forward, exons);
    let qidx = GeneQuantIndex::build(1, &[tx]);
    let jaccard_rows = vec![
        mk_jrow((1_200, 3_000), (18, 17, 1), (38, 18), 0.47),
        mk_jrow((3_079, 5_000), (16, 16, 0), (16, 36), 0.44),
        mk_jrow((1_200, 5_000), (20, 1, 19), (38, 36), 0.52),
    ];
    let snp = mk_var(
        5_150,
        (36, 4),
        VariantClassification::GermlineSnp,
        "1|0",
        Some(1),
    );
    let summary = AlignBatchSummary {
        total_fragments: 40,
        mapped_fragments: 40,
        spliced_fragments: 36,
        loci: vec![Some(mk_loc(5_050, 5_250, 0))],
        jaccard_rows: jaccard_rows.clone(),
        outrigger_events: OutriggerEventSummary::default(),
        variant_calls: vec![snp],
        ..AlignBatchSummary::default()
    };

    let gene_records = qidx.quantify_batch(&summary);
    let toxic = detect_toxic_exons_and_nmd(&qidx, &jaccard_rows, &gene_records);
    assert_eq!(toxic.len(), 1);
    let c = &toxic[0];
    assert_eq!(c.gene_name, "TIMMDC1");
    assert_eq!(
        (
            c.upstream_donor,
            c.pseudoexon_start,
            c.pseudoexon_end,
            c.downstream_acceptor
        ),
        (1_200, 3_000, 3_079, 5_000)
    );
    assert_eq!((c.pseudo_len, c.canonical_skip_count), (79, 20));
    assert_eq!((c.h1_alt_count, c.h2_ref_count), (33, 1));
    assert!(c.is_frameshift && c.asj_h1_fraction > 0.95 && c.nmd_coupled_ase);
}

fn mk_quant_rec(gene_id: &str, tpm: f64, (h1, h2): (u32, u32), ase_fdr: f64) -> GeneQuantRecord {
    let n = h1 + h2;
    let af = if n > 0 {
        f64::from(h1) / f64::from(n)
    } else {
        0.5
    };
    GeneQuantRecord {
        gene_id: gene_id.into(),
        gene_name: gene_id.into(),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exonic_length: 1_500,
        raw_fragments: 100,
        spliced_fragments: 50,
        cpm: tpm,
        tpm,
        h1_alt_count: h1,
        h2_ref_count: h2,
        ase_alt_fraction: af,
        ase_p_value: ase_fdr,
        ase_padj_fdr: ase_fdr,
    }
}

fn build_case_control_cohorts() -> (Vec<Vec<GeneQuantRecord>>, Vec<Vec<GeneQuantRecord>>) {
    let controls = [0.0_f64, 2.0, -1.5, 1.0]
        .into_iter()
        .map(|d| {
            vec![
                mk_quant_rec("G_NMD_DOWN", 120.0 + d, (25, 25), 1.0),
                mk_quant_rec("G_UP", 15.0 + 0.3 * d, (10, 10), 1.0),
                mk_quant_rec("G_HK1", 200.0 + d, (20, 20), 1.0),
                mk_quant_rec("G_HK2", 180.0 - d, (18, 18), 1.0),
                mk_quant_rec("G_HK3", 250.0 + d, (22, 22), 1.0),
            ]
        })
        .collect();
    let cases = [0.0_f64, 1.0, -1.0, 0.5]
        .into_iter()
        .map(|d| {
            vec![
                mk_quant_rec("G_NMD_DOWN", 25.0 + d, (2, 38), 1e-7),
                mk_quant_rec("G_UP", 95.0 + d, (12, 12), 1.0),
                mk_quant_rec("G_HK1", 201.0 + d, (20, 20), 1.0),
                mk_quant_rec("G_HK2", 179.0 - d, (18, 18), 1.0),
                mk_quant_rec("G_HK3", 249.0 + d, (22, 22), 1.0),
            ]
        })
        .collect();
    (controls, cases)
}

#[test]
fn compare_case_control_expression_recovers_de_and_nmd_depleted_genes_with_bh_fdr() {
    let (controls, cases) = build_case_control_cohorts();
    let calls = compare_case_control_expression(&controls, &cases);
    assert_eq!(calls.len(), 5);

    let nmd = &calls[0];
    assert_eq!(nmd.gene_id, "G_NMD_DOWN");
    assert!(nmd.log2_fold_change < -2.1 && nmd.padj_fdr < 0.01);
    assert!(nmd.is_significant_de && nmd.nmd_coupled_ase);

    let up = &calls[1];
    assert_eq!(up.gene_id, "G_UP");
    assert!(up.log2_fold_change > 2.4 && up.padj_fdr < 0.01);
    assert!(up.is_significant_de && !up.nmd_coupled_ase);

    assert!(
        calls[2..]
            .iter()
            .all(|hk| !hk.is_significant_de && !hk.nmd_coupled_ase && hk.padj_fdr > 0.20)
    );
}
