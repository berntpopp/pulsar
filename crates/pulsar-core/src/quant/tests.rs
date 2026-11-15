use super::*;
use crate::splicing::{Fraser2JaccardRow, OutriggerEventSummary, PackedJunctionKey};

fn fixture_index() -> GeneQuantIndex {
    let t1 = QuantTranscript {
        transcript_id: "T1".into(),
        gene_id: "ENSG1".into(),
        gene_name: "G1".into(),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_200), (100_000, 100_300)],
    };
    let t2 = QuantTranscript {
        transcript_id: "T2".into(),
        gene_id: "ENSG_I".into(),
        gene_name: "GI".into(),
        chrom_id: 0,
        strand: SpliceStrand::Reverse,
        exons: vec![(3_000, 4_500)],
    };
    GeneQuantIndex::build(1, &[t1, t2])
}

fn loc(start: u32, end: u32, is_spliced: bool) -> FragmentLocus {
    FragmentLocus {
        chrom_id: 0,
        start,
        end,
        edit_distance: 0,
        is_spliced,
    }
}

#[test]
fn tpm_cpm_spliced_endpoint_and_ase_fdr_are_exact() {
    let qidx = fixture_index();
    let (spl, nst) = (loc(1_100, 100_100, true), loc(3_200, 3_450, false));
    assert_eq!(qidx.lookup_fragment_gene(&spl), Some(0));
    assert_eq!(qidx.lookup_fragment_gene(&nst), Some(1));
    let key = PackedJunctionKey::new(0, 1_200, 100_000, SpliceStrand::Forward)
        .unwrap_or(PackedJunctionKey(0));
    let jrow = Fraser2JaccardRow {
        key,
        split_count: 20,
        h1_alt_count: 18,
        h2_ref_count: 2,
        donor_split_sum: 20,
        acceptor_split_sum: 20,
        unsplit_donor: 0,
        unsplit_acceptor: 0,
        jaccard: 1.0,
    };
    let acc_snp = CalledVariant {
        pos_0b: 100_100,
        ref_count: 2,
        alt_count: 18,
        genotype: "1|0".into(),
        phase_set_1b: Some(1),
        ..CalledVariant::default()
    };
    let sum = AlignBatchSummary {
        total_fragments: 4,
        mapped_fragments: 4,
        spliced_fragments: 3,
        tier0_verifications: 4,
        vcf_alt_phased_fragments: 3,
        loci: vec![Some(spl), Some(spl), Some(spl), Some(nst)],
        jaccard_rows: vec![jrow],
        outrigger_events: OutriggerEventSummary::default(),
        variant_calls: vec![acc_snp],
    };
    let recs = qidx.quantify_batch(&sum);
    let cpm_s: f64 = recs.iter().map(|r| r.cpm).sum();
    let tpm_s: f64 = recs.iter().map(|r| r.tpm).sum();
    assert!((cpm_s - 1_000_000.0).abs() < 1e-6 && (tpm_s - 1_000_000.0).abs() < 1e-6);
    assert_eq!((recs[0].raw_fragments, recs[0].h1_alt_count), (3, 18));
    assert!((recs[0].ase_alt_fraction - 0.90).abs() < 1e-9 && recs[0].ase_padj_fdr < 1e-3);
    let tsv = format_gene_quant_tsv(&recs, &["chrX".into()]);
    assert!(tsv.contains("ENSG1\tG1\tchrX\t+\t500\t3\t3") && recs[0].is_mae());
    let p0 = recs[0].ase_p_value;
    assert!((p0..p0 * 10.0).contains(&recs[0].aneva_dot_p(0.02)));
}
