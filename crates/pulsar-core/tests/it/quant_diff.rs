use pulsar_core::aligner::{AlignBatchSummary, FragmentLocus};
use pulsar_core::quant::{
    CalledVariant, GeneFragmentCounts, GeneQuantIndex, GeneQuantRecord, QuantTranscript,
    VariantClassification, compare_case_control_expression, detect_toxic_exons_and_nmd,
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
        ..FragmentLocus::default()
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
        ambiguous_split: 0,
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
    let (fwd, rev) = (SpliceStrand::Forward, SpliceStrand::Reverse);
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

    let recs = qidx.quantify_counts(GeneFragmentCounts::default(), &summary);
    assert_eq!(recs.len(), 3);
    assert_eq!((recs[0].h1_alt_count, recs[0].h2_ref_count), (29, 1)); // deepest site of the set
    assert!((recs[0].ase_alt_fraction - 29.0 / 30.0).abs() < 1e-9 && recs[0].ase_padj_fdr < 1e-6);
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

    let gene_records = qidx.quantify_counts(GeneFragmentCounts::default(), &summary);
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

#[test]
fn annotated_cassette_exon_with_skip_reads_and_antisense_juncs_yield_zero_toxic_candidates() {
    use pulsar_core::quant::compare_case_control_with_toxic_exons;
    let exons = vec![(1_000, 1_200), (2_500, 2_600), (5_000, 5_300)];
    let tx = mk_tx("ENSG_CASSETTE", "CASS1", SpliceStrand::Forward, exons);
    let qidx = GeneQuantIndex::build(1, &[tx]);
    let rev_k = PackedJunctionKey::new(0, 3_079, 5_000, SpliceStrand::Reverse)
        .unwrap_or(PackedJunctionKey(0));
    let mut rev_r = mk_jrow((3_079, 5_000), (12, 6, 6), (12, 12), 0.5);
    rev_r.key = rev_k;
    let jrows = vec![
        mk_jrow((1_200, 2_500), (20, 10, 10), (30, 20), 0.6),
        mk_jrow((1_200, 2_480), (8, 4, 4), (30, 8), 0.2),
        mk_jrow((2_600, 5_000), (20, 10, 10), (20, 30), 0.6),
        mk_jrow((1_200, 5_000), (10, 5, 5), (30, 30), 0.2),
        mk_jrow((1_200, 3_000), (12, 1, 0), (30, 12), 0.3),
        rev_r,
    ];
    let recs = vec![mk_quant_rec("ENSG_CASSETTE", 50.0, (2, 0), 1.0)];
    let cands = detect_toxic_exons_and_nmd(&qidx, &jrows, &recs);
    assert!(
        cands.is_empty(),
        "annotated cassette (including 20 bp A3SS extension) + antisense pair must be ignored"
    );

    // In-frame cryptic candidate inside annotated intron 2_600..5_000 with < MIN_ASE_DEPTH has !nmd_coupled_ase
    let jrows_cryptic = vec![
        mk_jrow((2_600, 3_000), (10, 1, 0), (20, 10), 0.4),
        mk_jrow((3_060, 5_000), (10, 1, 0), (10, 20), 0.4),
    ];
    let cands2 = detect_toxic_exons_and_nmd(&qidx, &jrows_cryptic, &recs);
    assert_eq!(cands2.len(), 1);
    assert!(!cands2[0].nmd_coupled_ase);
    let s = std::slice::from_ref(&recs);
    let de = compare_case_control_with_toxic_exons(s, s, &cands2);
    assert!(!de[0].nmd_coupled_ase);
}

#[test]
fn combined_ase_does_not_double_count_non_overlapping_snp_and_junction() {
    let tx = mk_tx(
        "ENSG_ASE",
        "ASE1",
        SpliceStrand::Forward,
        vec![(1_000, 1_300), (2_000, 2_300), (3_000, 3_500)],
    );
    let qidx = GeneQuantIndex::build(1, &[tx]);
    let snp_phased = mk_var(
        1_100,
        (2, 18),
        VariantClassification::GermlineSnp,
        "1|0",
        Some(1),
    );
    let snp_unphased_with_ps = mk_var(
        1_200,
        (5, 5),
        VariantClassification::GermlineSnp,
        "0/1",
        Some(99),
    );
    assert_eq!(
        snp_unphased_with_ps.phased_h1_h2_counts(),
        Some((5, 5, None))
    );
    let jrow = mk_jrow((2_300, 3_000), (16, 14, 2), (16, 16), 1.0);
    let sum = AlignBatchSummary {
        total_fragments: 20,
        mapped_fragments: 20,
        spliced_fragments: 16,
        loci: vec![Some(mk_loc(1_050, 3_200, 0))],
        jaccard_rows: vec![jrow],
        variant_calls: vec![snp_phased],
        ..AlignBatchSummary::default()
    };
    let recs = qidx.quantify_counts(GeneFragmentCounts::default(), &sum);
    assert_eq!((recs[0].h1_alt_count, recs[0].h2_ref_count), (18, 2));
}

#[test]
fn case_control_nmd_coupled_ase_rejects_upregulated_and_single_low_depth_outlier() {
    let ctrl = vec![
        vec![
            mk_quant_rec("G_UP_ASE", 20.0, (20, 20), 1.0),
            mk_quant_rec("G_LOW_OUT", 100.0, (20, 20), 1.0),
            mk_quant_rec("G_OPP_PHASE", 120.0, (20, 20), 1.0),
        ];
        4
    ];
    let cases = vec![
        vec![
            mk_quant_rec("G_UP_ASE", 80.0, (36, 4), 1.0),
            mk_quant_rec("G_LOW_OUT", 95.0, (5, 0), 1.0),
            mk_quant_rec("G_OPP_PHASE", 30.0, (2, 38), 1e-6),
        ],
        vec![
            mk_quant_rec("G_UP_ASE", 82.0, (36, 4), 1.0),
            mk_quant_rec("G_LOW_OUT", 96.0, (20, 20), 1.0),
            mk_quant_rec("G_OPP_PHASE", 28.0, (38, 2), 1e-6),
        ],
        vec![
            mk_quant_rec("G_UP_ASE", 79.0, (36, 4), 1.0),
            mk_quant_rec("G_LOW_OUT", 94.0, (20, 20), 1.0),
            mk_quant_rec("G_OPP_PHASE", 31.0, (2, 38), 1e-6),
        ],
        vec![
            mk_quant_rec("G_UP_ASE", 81.0, (36, 4), 1.0),
            mk_quant_rec("G_LOW_OUT", 95.0, (20, 20), 1.0),
            mk_quant_rec("G_OPP_PHASE", 29.0, (38, 2), 1e-6),
        ],
    ];
    let calls = compare_case_control_expression(&ctrl, &cases);
    assert!(
        !calls[0].nmd_coupled_ase,
        "upregulated gene must not be NMD-coupled"
    );
    assert!(
        !calls[1].nmd_coupled_ase,
        "single 5:0 sample diluted by 3x 20:20 must not fire"
    );
    assert!(
        calls[2].nmd_coupled_ase,
        "opposite-phase samples must preserve ASE deviation"
    );
    assert!((calls[2].case_ase_alt_fraction - 0.95).abs() < 1e-9);

    let skew_ctrl: Vec<_> = [0.0, 0.0, 0.0, 100.0]
        .into_iter()
        .map(|t| vec![mk_quant_rec("G_SKEW", t, (10, 10), 1.0)])
        .collect();
    let skew_case: Vec<_> = [10.0, 10.0, 10.0, 10.0]
        .into_iter()
        .map(|t| vec![mk_quant_rec("G_SKEW", t, (10, 10), 1.0)])
        .collect();
    let skew_de = compare_case_control_expression(&skew_ctrl, &skew_case);
    assert!(skew_de[0].log2_fold_change > 0.0 && skew_de[0].t_stat > 0.0);
}

#[test]
fn gene_quant_index_cross_bin_lookup_and_short_spliced_span_are_exact() {
    let mut t0 = mk_tx("G_CHR0", "GC0", SpliceStrand::Forward, vec![(100, 300)]);
    t0.chrom_id = 0;
    let mut t1 = mk_tx(
        "G_CHR1",
        "GC1",
        SpliceStrand::Forward,
        vec![(1_030, 1_200), (50_000, 50_200)],
    );
    t1.chrom_id = 1;
    let qidx = GeneQuantIndex::build(2, &[t0, t1]);
    // Position 1010 is in bin 0 (1010 >> 10 == 0), within 50 bp of exon starting at 1030 in bin 1
    assert_eq!(qidx.lookup_pos(1, 1_010), Some(1));
    // Deep-intronic position 25_000 on chrom 1 hits partition_point fallback
    assert_eq!(qidx.lookup_pos(1, 25_000), Some(1));
    // Short spliced fragment (span 100 <= 2 * 75) does not double-count overlap
    let short_spl = FragmentLocus {
        chrom_id: 0,
        start: 150,
        end: 250,
        edit_distance: 0,
        is_spliced: true,
        ..FragmentLocus::default()
    };
    // #368: blocks replace the endpoint rule; the 100 bp fragment as one block is still gene 0
    assert_eq!(qidx.lookup_blocks_gene(&short_spl, &[(150, 250)]), Some(0));
}

fn mk_ref(n: usize) -> Vec<u8> {
    const P: &[u8; 31] = b"ACTGACTGAACCTTGGACTGATCGTAGCTAG";
    (0..n).map(|i| P[i % 31]).collect()
}

#[test]
fn phasing_single_exon_on_gtf_chrom_5p_clip_and_singleton_linked_indel_work() {
    use crate::aligner_long::{idx as s4_idx, make_aln as s4_aln, sp as s4_sp};
    use pulsar_core::phasing::{PhasingConfig, VariantClass, phase_long_alignments};

    let mut r = mk_ref(12_000);
    r[1_500..1_502].copy_from_slice(b"GT");
    r[2_498..2_500].copy_from_slice(b"AG");
    r[8_195..8_206].copy_from_slice(b"CTGACTAGTCA");
    r[8_255..8_270].copy_from_slice(b"ATCGATGCTAGTCGA");
    r[8_595..8_610].copy_from_slice(b"GCTAGTCATCGATGC");
    let ex = [vec![(1_000, 1_500), (2_500, 3_000)]];
    let index = s4_idx(&r, &ex, SpliceStrand::Forward);

    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let is_alt = i < 4;
        let mut seq = vec![b'C'; 420];
        let mut body = r[8_100..8_750].to_vec();
        if is_alt {
            body[8_200 - 8_100] = b'G';
            body.drain((8_600 - 8_100)..(8_603 - 8_100));
            body.drain((8_260 - 8_100)..(8_263 - 8_100));
        }
        seq.extend_from_slice(&body);
        reads.push(seq);
        let mut a = s4_aln(vec![s4_sp(8_100, 8_750)], vec![]);
        (a.q_start, a.q_end) = (420, if is_alt { 1_064 } else { 1_070 });
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let snp = rep
        .variants
        .iter()
        .find(|v| v.pos_0b == 8_200)
        .expect("SNP called");
    assert_eq!(
        (snp.class, rep.indels.len()),
        (VariantClass::GermlineHet, 2)
    );
    assert_eq!(snp.phase_set_1b, rep.indels[0].phase_set_1b);
    assert!(snp.phase_set_1b.is_some() && rep.indels[1].phase_set_1b.is_none());
    let tx_s = mk_tx("G_S", "GS", SpliceStrand::Forward, vec![(8_000, 9_000)]);
    let qidx = GeneQuantIndex::build(1, &[tx_s]);
    let mut calls = vec![CalledVariant::from_discovered_snp(snp)];
    calls.extend(rep.indels.iter().map(CalledVariant::from_discovered_indel));
    let sum = AlignBatchSummary {
        variant_calls: calls,
        ..AlignBatchSummary::default()
    };
    let recs = qidx.quantify_counts(GeneFragmentCounts::default(), &sum);
    assert_eq!(recs[0].h1_alt_count + recs[0].h2_ref_count, 8);
}

#[test]
fn two_exon_read_with_deletion_in_exon1_anchors_exon2_without_cursor_drift() {
    use crate::aligner_long::{idx as s4_idx, jn as s4_junc, make_aln as s4_aln, sp as s4_sp};
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    use pulsar_core::phasing_indel::DiscoveredRnaIndel;
    let mnp = DiscoveredRnaIndel {
        chrom_id: 0,
        pos_0b: 500,
        ref_allele: b"AC".to_vec(),
        alt_allele: b"TG".to_vec(),
        delta_len: 0,
        is_frameshift: false,
        ref_count: 5,
        alt_count: 5,
        depth: 10,
        af: 0.5,
        gq: 40,
        strand: SpliceStrand::Forward,
        phase_set_1b: None,
        alt_on_hap1: false,
        hom_alt: false,
    };
    assert_eq!(
        CalledVariant::from_discovered_indel(&mnp).classification,
        VariantClassification::Other
    );

    let mut r = mk_ref(6_000);
    r[1_400..1_402].copy_from_slice(b"GT");
    r[2_998..3_000].copy_from_slice(b"AG");
    r[1_195..1_210].copy_from_slice(b"ATCGATGCTAGTCGA");
    r[3_150..3_165].copy_from_slice(b"GCTAGTCATCGATGC");
    let ex = [vec![(1_000, 1_400), (3_000, 3_400)]];
    let index = s4_idx(&r, &ex, SpliceStrand::Forward);

    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let is_alt = i < 4;
        let mut ex1 = r[1_050..1_400].to_vec();
        let mut ex2 = r[3_000..3_300].to_vec();
        if is_alt {
            ex1.drain((1_200 - 1_050)..(1_209 - 1_050));
            ex2.drain((3_155 - 3_000)..(3_158 - 3_000));
        }
        ex1.extend_from_slice(&ex2);
        let q_len = u32::try_from(ex1.len()).unwrap_or(0);
        reads.push(ex1);
        let mut a = s4_aln(
            vec![s4_sp(1_050, 1_400), s4_sp(3_000, 3_300)],
            vec![s4_junc(1_400, 3_000)],
        );
        a.q_end = q_len;
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    assert_eq!(
        rep.indels.len(),
        2,
        "both exon-1 and exon-2 deletions must be recovered"
    );
    assert!(rep.indels.iter().all(|d| d.strand == SpliceStrand::Forward));
}

#[test]
fn close_neighbor_het_snps_3bp_apart_and_multi_isoform_constitutive_exon_seeding() {
    use crate::aligner_long::{idx as s4_idx, make_aln as s4_aln, sp as s4_sp};
    use pulsar_core::aligner::{AlignConfig, align_long_read, align_pair_mates};
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    use pulsar_core::seq::PackedRead2Bit;

    let mut state = 0x9E37_79B9_usize;
    let mut r: Vec<u8> = (0..30_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[state & 3]
        })
        .collect();
    r[1_200..1_215].copy_from_slice(b"ATCGATGCTAGTCGA");
    r[1_500..1_515].copy_from_slice(b"GCTAGTCATCGATGC");
    let mut txs = Vec::new();
    for i in 0..34u32 {
        let acc = 2_000 + i * 500;
        r[1_598..1_600].copy_from_slice(b"GT");
        r[(acc as usize - 2)..acc as usize].copy_from_slice(b"AG");
        txs.push(vec![(1_000, 1_600), (acc, acc + 300)]);
    }
    let mut index = s4_idx(&r, &txs, SpliceStrand::Forward);
    index.total_seeds = 50_000_001;
    let r1 = PackedRead2Bit::from_ascii(&r[1_420..1_520], &[b'I'; 100]);
    let r2 = PackedRead2Bit::from_ascii(&r[1_490..1_590], &[b'I'; 100]).revcomp();
    let (m1, m2) = align_pair_mates(&index, &r1, &r2, &AlignConfig::default());
    assert_eq!(m1.map(|m| m.start_pos()), Some(1_420));
    assert_eq!(m2.map(|m| m.start_pos()), Some(1_490));

    let l_aln = align_long_read(&index, &r[1_460..1_595], &AlignConfig::default());
    assert_eq!(l_aln.as_ref().map(|a| a.start), Some(1_460));
    index.total_seeds = 0;

    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..12 {
        let mut s = r[1_050..1_580].to_vec();
        if i < 6 {
            s[1_205 - 1_050] = b'A';
            s[1_208 - 1_050] = b'C';
        }
        if i < 4 {
            s[1_505 - 1_050] = b'A';
            if i >= 2 {
                s[1_507 - 1_050] = if i == 2 { b'G' } else { b'C' };
            }
        }
        let q_len = u32::try_from(s.len()).unwrap_or(0);
        reads.push(s);
        let mut a = s4_aln(vec![s4_sp(1_050, 1_580)], vec![]);
        a.q_end = q_len;
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let pos_list: Vec<u32> = rep.variants.iter().map(|v| v.pos_0b).collect();
    assert!(pos_list.contains(&1_205) && pos_list.contains(&1_208));
    assert!(!pos_list.contains(&1_505));
}

#[test]
fn excessive_genomic_repeat_distinguishes_virtual_isoforms_from_genomic_loci() {
    use pulsar_core::aligner::{VIRTUAL_COORD_BASE, is_excessive_genomic_repeat};
    use pulsar_core::index::PulsarHashRecord;
    use pulsar_core::stats::{exact_binomial_two_sided_p, fisher_exact_two_sided_2x2};
    let mk_hits = |n_gen: usize, n_virt: usize| -> Vec<PulsarHashRecord> {
        (0..n_gen)
            .map(|i| PulsarHashRecord::new_hit(1, 0, false, u32::try_from(i).unwrap_or(0)))
            .chain((0..n_virt).map(|i| {
                PulsarHashRecord::new_hit(
                    1,
                    0,
                    false,
                    VIRTUAL_COORD_BASE + u32::try_from(i).unwrap_or(0),
                )
            }))
            .collect()
    };
    assert!(!is_excessive_genomic_repeat(&mk_hits(0, 33), 32));
    assert!(!is_excessive_genomic_repeat(&mk_hits(7, 26), 32));
    assert!(is_excessive_genomic_repeat(&mk_hits(8, 25), 32));
    assert!(!is_excessive_genomic_repeat(&mk_hits(8, 24), 32));
    assert!((exact_binomial_two_sided_p(12, 10) - 0.001_953_125).abs() < 1e-6);
    assert!(fisher_exact_two_sided_2x2(10, 0, 0, 10) < 1e-4);
    let tx = mk_tx("G_INT", "GI", SpliceStrand::Forward, vec![(1_200, 1_300)]);
    let qidx = GeneQuantIndex::build(1, &[tx]);
    let l = mk_loc(1_000, 1_500, 0);
    assert_eq!(qidx.lookup_blocks_gene(&l, &[(l.start, l.end)]), Some(0));
    let host = mk_tx(
        "GH",
        "GH",
        SpliceStrand::Forward,
        vec![(10_000, 10_100), (14_900, 15_000)],
    );
    let nest = mk_tx("GN", "GN", SpliceStrand::Forward, vec![(10_050, 14_500)]);
    let qidx2 = GeneQuantIndex::build(1, &[host, nest]);
    let blocks = [(10_000, 10_100), (14_900, 15_000)]; // #368: a spliced host read's blocks
    assert_eq!(
        qidx2.lookup_blocks_gene(&mk_loc(10_000, 15_000, 0), &blocks),
        Some(0)
    );
    let ctrl = vec![vec![mk_quant_rec("G_COV", 100.0, (10, 10), 1.0)]; 4];
    let mut cases = vec![vec![mk_quant_rec("G_COV", 20.0, (0, 0), 1.0)]; 4];
    cases[0][0] = mk_quant_rec("G_COV", 20.0, (18, 2), 0.02);
    let de = compare_case_control_expression(&ctrl, &cases);
    assert!((de[0].case_ase_padj_fdr - 0.02).abs() < 1e-9 && de[0].nmd_coupled_ase);
}

#[test]
fn internal_exon_fallback_covered_ase_bonferroni_and_cumulative_indel_drift_work() {
    use crate::aligner_long::{idx as s4_idx, make_aln as s4_aln, sp as s4_sp};
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    use pulsar_core::splicing::{
        Fraser2OutlierConfig, recompute_cohort_leave_one_out_beta_binomial,
    };

    let cfg = Fraser2OutlierConfig::default();
    let cohort: Vec<Vec<_>> = (0..12)
        .map(|s| {
            let (sp, j) = if s == 0 { (2, 0.05) } else { (38, 0.95) };
            vec![mk_jrow((1_000, 2_000), (sp, 0, 0), (40, sp), j)]
        })
        .collect();
    assert_eq!(
        recompute_cohort_leave_one_out_beta_binomial(&cohort, &cfg).len(),
        1
    );

    let (mut st, mut prev) = (1u64, 0usize);
    let r: Vec<u8> = (0..4_000)
        .map(|_| {
            st = st.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            prev = (prev + 1 + ((st >> 32) as usize % 3)) & 3;
            b"ACGT"[prev]
        })
        .collect();
    let index = s4_idx(&r, &[vec![(500, 3_500)]], SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let mut s = r[600..3_200].to_vec();
        if i < 4 {
            for p in [900usize, 1_600, 2_400] {
                s[p - 600] = if r[p] == b'A' { b'G' } else { b'A' };
            }
            for del in [2_200usize, 2_050, 1_900, 1_750, 1_400, 1_250, 1_100] {
                s.drain((del - 600)..(del + 8 - 600));
            }
        }
        let mut a = s4_aln(vec![s4_sp(600, 3_200)], vec![]);
        a.q_end = u32::try_from(s.len()).unwrap_or(0);
        reads.push(s);
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    assert!(
        rep.variants
            .iter()
            .any(|v| v.pos_0b == 2_400 && v.phase_set_1b == Some(901))
    );
}
