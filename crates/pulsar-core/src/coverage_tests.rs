use super::*;
use crate::aligner_verify::MAX_MATE_JUNCS;
use crate::realign::RealignTier;
use crate::splicing::AlignedSpan;

/// The whole `BedGraph` text.
pub(super) fn bedgraph(acc: &mut CoverageAccumulator, names: &[&str]) -> String {
    let mut out = String::new();
    let _ = acc.write_bedgraph(names, |s| {
        out.push_str(s);
        Ok::<(), ()>(())
    });
    out
}

pub(super) fn mock_spliced_mate(nh: u8, spans: &[(u32, u32)]) -> MateAlignment {
    let mut sp_arr = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    for (i, &(s, e)) in spans.iter().enumerate() {
        sp_arr[i] = AlignedSpan::new(s, e, u16::try_from(e - s).unwrap_or(0));
    }
    MateAlignment {
        chrom_id: 0,
        is_rc: false,
        edit_distance: 0,
        core_edits: 0,
        soft_clipped: 0,
        alt_matches: 0,
        hp: 0,
        ps: 0,
        nh,
        r_start: 0,
        r_end: 100,
        indel_r_pos: 0,
        indel_delta: 0,
        tier: RealignTier::Tier0HammingVcf,
        span_cnt: u8::try_from(spans.len()).unwrap_or(0),
        junc_cnt: 0,
        spans: sp_arr,
        junctions: [crate::splicing::CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Forward);
            MAX_MATE_JUNCS],
    }
}

#[test]
fn test_megadepth_prefix_sum_and_disjoint_exons() {
    let txs = vec![
        QuantTranscript {
            transcript_id: "tx1".to_owned(),
            gene_id: "ENSG1".to_owned(),
            gene_name: "G1".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 200), (300, 400)],
        },
        QuantTranscript {
            transcript_id: "tx2".to_owned(),
            gene_id: "ENSG1".to_owned(),
            gene_name: "G1".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(150, 250), (300, 400)],
        },
    ];
    let disjoint = build_disjoint_exons(1, &txs);
    assert_eq!(disjoint.len(), 4);
    assert_eq!(
        disjoint
            .iter()
            .map(|d| (d.start, d.end))
            .collect::<Vec<_>>(),
        vec![(100, 150), (150, 200), (200, 250), (300, 400)]
    );
    let mut acc = CoverageAccumulator::new(1);
    let m_uniq = mock_spliced_mate(1, &[(100, 200), (300, 350)]);
    let m_multi = mock_spliced_mate(5, &[(150, 250)]);
    acc.record_mates(&[(Some(m_uniq), Some(m_multi))]);
    let bg = bedgraph(&mut acc, &["chr1"]);
    let cov = acc.finish(&disjoint, &[1_000]);
    assert_eq!(cov.auc_all, 100 + 50 + 100);
    assert_eq!(cov.auc_q10, 100 + 50);
    assert_eq!(cov.exonic_auc_all, 250);
    assert_eq!(cov.exon_coverage[0].base_sum_all, 50);
    assert_eq!(cov.exon_coverage[1].base_sum_all, 100);
    assert_eq!(cov.exon_coverage[1].base_sum_q10, 50);
    assert!(bg.contains("chr1\t100\t150\t1\n"));
    assert!(bg.contains("chr1\t150\t200\t2\n"));
    assert!(bg.contains("chr1\t200\t250\t1\n"));
    assert!(bg.contains("chr1\t300\t350\t1\n"));
}

#[test]
fn test_irfinder_intron_subtraction_and_interleaved_nested_genes() {
    let txs = vec![
        QuantTranscript {
            transcript_id: "tx_host".to_owned(),
            gene_id: "ENSG_HOST".to_owned(),
            gene_name: "HOST".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 200), (400, 500)],
        },
        QuantTranscript {
            transcript_id: "tx_nested".to_owned(),
            gene_id: "ENSG_NESTED".to_owned(),
            gene_name: "NESTED".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: vec![(250, 300)],
        },
    ];
    let disjoint = build_disjoint_exons(1, &txs);
    // Coordinate-sorted disjoint_exons interleaves HOST(100..200), NESTED(250..300), HOST(400..500).
    // Per-gene grouping ensures NESTED produces 0 introns and HOST produces 1 intron (200..400)
    // trimmed to (205..395) minus NESTED exon (250..300) -> clean sub-intervals (205..250) + (300..395) = 140 bp.
    let mut acc = CoverageAccumulator::new(1);
    let m_intron = mock_spliced_mate(1, &[(200, 400)]);
    acc.record_mates(&[(Some(m_intron), None)]);
    let cov = acc.finish(&disjoint, &[20_000]);
    assert_eq!(cov.intron_retention.len(), 1);
    let ir = &cov.intron_retention[0];
    assert_eq!(ir.gene_id, "ENSG_HOST");
    assert_eq!((ir.start, ir.end), (200, 400));
    assert_eq!(ir.clean_length, 140);
    assert_eq!(ir.base_sum_all, 140);
    assert_eq!(ir.base_sum_q10, 140);
    assert!((compute_ir_ratio(ir.mean_depth_all, 1.0) - 0.5).abs() < 1e-6);
    let tsv = format_region_coverage_tsv(&cov.intron_retention, &["chr1"]);
    assert!(tsv.contains("chr1\t200\t400\t+\tENSG_HOST\tHOST\t140\t140\t140\t1.0000\t1.0000"));
}

#[test]
fn test_artdeco_dog_forward_and_reverse_truncation() {
    let txs = vec![
        QuantTranscript {
            transcript_id: "tx_fwd".to_owned(),
            gene_id: "ENSG_FWD".to_owned(),
            gene_name: "FWD".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(1_000, 2_000)],
        },
        QuantTranscript {
            transcript_id: "tx_downstream".to_owned(),
            gene_id: "ENSG_DOWN".to_owned(),
            gene_name: "DOWN".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(3_500, 4_500)],
        },
        QuantTranscript {
            transcript_id: "tx_rev".to_owned(),
            gene_id: "ENSG_REV".to_owned(),
            gene_name: "REV".to_owned(),
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: vec![(10_000, 11_000)],
        },
    ];
    let disjoint = build_disjoint_exons(1, &txs);
    let mut acc = CoverageAccumulator::new(1);
    let m_dog = mock_spliced_mate(1, &[(2_000, 4_000), (7_000, 8_000)]);
    acc.record_mates(&[(Some(m_dog), None)]);
    let cov = acc.finish(&disjoint, &[20_000]);
    let fwd_dog = cov
        .dog_readthrough
        .iter()
        .find(|r| r.gene_id == "ENSG_FWD")
        .expect("fwd DoG");
    // Forward 4 kb post-TES window (2000..6000) minus DOWN (3500..4500) -> (2000..3500) + (4500..6000) = 3000 bp clean.
    // Read (2000..4000) overlaps clean sub-interval (2000..3500) for 1500 bp.
    assert_eq!((fwd_dog.start, fwd_dog.end), (2_000, 6_000));
    assert_eq!(fwd_dog.clean_length, 3_000);
    assert_eq!(fwd_dog.base_sum_all, 1_500);
    let rev_dog = cov
        .dog_readthrough
        .iter()
        .find(|r| r.gene_id == "ENSG_REV")
        .expect("rev DoG");
    assert_eq!((rev_dog.start, rev_dog.end), (6_000, 10_000));
    assert_eq!(rev_dog.clean_length, 4_000);
    assert_eq!(rev_dog.base_sum_all, 1_000);
}

#[test]
fn test_overlapping_inward_mate_pair_not_double_counted() {
    let m1 = mock_spliced_mate(1, &[(100, 200)]);
    let mut m2 = mock_spliced_mate(1, &[(150, 250)]);
    m2.is_rc = true;
    let mut acc = CoverageAccumulator::new(1);
    acc.record_mates(&[(Some(m1), Some(m2))]);
    assert_eq!(bedgraph(&mut acc, &["chr1"]), "chr1\t100\t250\t1\n");
    let cov = acc.finish(&[], &[1_000]);
    assert_eq!((cov.auc_all, cov.auc_q10), (150, 150));
}

#[test]
fn overlapping_pair_cuts_every_primary_span() {
    let five = [(100, 110), (200, 210), (300, 310), (400, 410), (500, 510)];
    let m1 = mock_spliced_mate(1, &five);
    let mut m2 = mock_spliced_mate(1, &[(505, 560)]);
    m2.is_rc = true;
    let mut acc = CoverageAccumulator::new(1);
    acc.record_mates(&[(Some(m1), Some(m2))]);
    // 50 bp of R1 + 50 bp of R2 past R1's 5th span; the 5-bp overlap counted once.
    assert_eq!(acc.finish(&[], &[1_000]).auc_all, 100);
}

/// Q6: a read-through window ends at the contig end on both strands, and its mean depth divides by
/// the bases that exist.
#[test]
fn dog_windows_stay_on_the_contig() {
    let tx = |id: &str, strand, exon| QuantTranscript {
        transcript_id: id.to_owned(),
        gene_id: id.to_owned(),
        gene_name: id.to_owned(),
        chrom_id: 0,
        strand,
        exons: vec![exon],
    };
    let txs = [
        tx("FWD", SpliceStrand::Forward, (7_000, 8_500)),
        tx("REV", SpliceStrand::Reverse, (1_000, 2_000)),
        tx("END", SpliceStrand::Forward, (9_000, 9_980)),
    ];
    let mut acc = CoverageAccumulator::new(1);
    acc.record_mates(&[(Some(mock_spliced_mate(1, &[(8_500, 9_000)])), None)]);
    let cov = acc.finish(&build_disjoint_exons(1, &txs), &[10_000]);
    let dog: Vec<_> = (cov.dog_readthrough.iter())
        .map(|r| (r.gene_id.as_str(), r.start, r.end, r.clean_length))
        .collect();
    // END has only 20 bp left, below the 50-bp minimum.
    assert_eq!(dog, [("REV", 0, 1_000, 1_000), ("FWD", 8_500, 10_000, 520)]);
    assert!((cov.dog_readthrough[1].mean_depth_all - 500.0 / 520.0).abs() < 1e-9);
}
