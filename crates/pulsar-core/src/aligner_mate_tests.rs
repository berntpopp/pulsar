use super::*;
use crate::aligner::{AlignConfig, IndexContig, IndexSnp, VariantSplicedIndex, align_pair_mates};
use crate::aligner_denovo::{
    classify_donor_dinuc, classify_dual_allele_motif, rescue_denovo_split_read,
    rescue_mate_near_anchor,
};
use crate::seq::{PackedRead2Bit, mix64};
use crate::splicing::{AlignedSpan, SpliceStrand};

#[test]
fn rescue_mate_near_spliced_anchor_skips_intronic_decoy_10mers() {
    let mut seq: Vec<u8> = (0..25_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xA11C_E001) & 3) as usize])
        .collect();
    let mate_seq = seq[21_100..21_200].to_vec();
    for copy_idx in 0..4usize {
        let base = 3_000 + copy_idx * 2_000;
        for &off in &[12usize, 25, 45, 75, 85] {
            seq[base + off..base + off + 10].copy_from_slice(&mate_seq[off..off + 10]);
        }
    }
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "c1".into(),
            seq,
        }],
        &[],
        &[],
    );
    let mut anchor = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (0, 0, 0, 0),
        (0, 100),
        AlignedSpan::new(1_000, 1_050, 50),
    );
    anchor.spans[1] = AlignedSpan::new(21_000, 21_050, 50);
    (anchor.span_cnt, anchor.junc_cnt) = (2, 1);
    let r2 = PackedRead2Bit::from_ascii(&mate_seq, &[b'I'; 100]).revcomp();
    let res = rescue_mate_near_anchor(&idx, &anchor, (&r2, true), &AlignConfig::default()).unwrap();
    assert_eq!(
        (res.start_pos(), res.end_pos(), res.edit_distance),
        (21_100, 21_200, 0)
    );
}

#[test]
fn reanchors_multimapping_r1_on_unique_r2_across_100kb_paralog() {
    let mut seq: Vec<u8> = (0..110_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xB22D_F002) & 3) as usize])
        .collect();
    let paralog = seq[2_000..2_500].to_vec();
    seq[102_000..102_500].copy_from_slice(&paralog);
    let c = IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    };
    let idx = VariantSplicedIndex::build(&[c], &[], &[]);
    let r1 = PackedRead2Bit::from_ascii(&seq[102_100..102_200], &[b'I'; 100]);
    let r2 = PackedRead2Bit::from_ascii(&seq[102_550..102_650], &[b'I'; 100]).revcomp();
    let (m1, m2) = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default());
    let (a, b) = (m1.unwrap(), m2.unwrap());
    assert_eq!(
        (a.start_pos(), b.start_pos(), a.nh, b.nh),
        (102_100, 102_550, 1, 1)
    );
}

#[test]
fn donor_dinuc_strand_mask_preserves_reverse_strand_under_het_snp_and_12_alt() {
    let mut seq: Vec<u8> = (0..4_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xC33E_1234) & 3) as usize])
        .collect();
    seq[1_200..1_202].copy_from_slice(b"CT");
    seq[2_198..2_200].copy_from_slice(b"AC");
    seq[500] = b'A';
    let snp = |pos_0b, alt_base| IndexSnp {
        chrom_id: 0,
        pos_0b,
        alt_base,
    };
    let snps = [snp(1_200, b'G'), snp(500, b'C'), snp(500, b'T')];
    let c = IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    };
    let idx = VariantSplicedIndex::build(&[c], &snps, &[]);
    let chr = &idx.chroms[0];
    assert_eq!(
        (
            chr.alt_base_at(500).unwrap_or(0),
            classify_donor_dinuc(chr, 1_200)
        ),
        (b'C', 3)
    );
    assert_eq!(
        classify_dual_allele_motif(chr, 1_200, 2_200),
        Some(SpliceStrand::Reverse)
    );
    let r1_seq = [&seq[1_140..1_200], &seq[2_200..2_260]].concat();
    let r1 = PackedRead2Bit::from_ascii(&r1_seq, &[b'I'; 120]);
    let r2 = PackedRead2Bit::from_ascii(&seq[2_300..2_400], &[b'I'; 100]).revcomp();
    let m1 = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default())
        .0
        .unwrap();
    assert_eq!(
        (m1.junc_cnt, m1.junctions_slice()[0].strand),
        (1, SpliceStrand::Reverse)
    );
    let mut alt2_seq = seq[450..550].to_vec();
    alt2_seq[50] = b'T';
    let r1_alt2 = PackedRead2Bit::from_ascii(&alt2_seq, &[b'I'; 100]);
    let r2_alt2 = PackedRead2Bit::from_ascii(&seq[600..700], &[b'I'; 100]).revcomp();
    let m_alt2 = align_pair_mates(&idx, &r1_alt2, &r2_alt2, &AlignConfig::default())
        .0
        .unwrap();
    assert_eq!((m_alt2.start_pos(), m_alt2.edit_distance), (450, 0));
}

#[test]
fn split_read_rescue_ranks_multi_vote_diagonals_above_24_single_vote_decoys() {
    let mut seq: Vec<u8> = (0..4_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xD44F_5678) & 3) as usize])
        .collect();
    seq[1_050..1_052].copy_from_slice(b"GT");
    seq[1_998..2_000].copy_from_slice(b"AG");
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[],
    );
    let raw = [&seq[1_000..1_050], &seq[2_000..2_060]].concat();
    let read = PackedRead2Bit::from_ascii(&raw, &[b'I'; 110]);
    let mut g_hits: Vec<(u8, u16, u32)> = (0..28u32).map(|i| (0, 0, 100 + i * 25)).collect();
    g_hits.extend([
        (0, 5, 1_005),
        (0, 20, 1_020),
        (0, 60, 2_010),
        (0, 80, 2_030),
    ]);
    let m =
        rescue_denovo_split_read(&idx, &read, false, &mut g_hits, &AlignConfig::default()).unwrap();
    assert_eq!(
        (m.span_cnt, m.junc_cnt, m.start_pos(), m.end_pos()),
        (2, 1, 1_000, 2_060)
    );
}

#[test]
fn build_n_runs_matches_is_acgt_across_8_byte_boundaries_and_u() {
    let seq = b"ACGTUacgtuNNACGTACGTNRACGTu";
    let got = build_n_runs(seq);
    assert_eq!(got, vec![(10, 12), (20, 22)]);
}

#[test]
fn junction_windows_past_the_coordinate_space_are_an_error_with_a_remedy() {
    use crate::aligner::{IndexLimitError, MAX_VIRTUAL_WINDOWS, check_window_count};
    let max = MAX_VIRTUAL_WINDOWS as usize;
    assert_eq!(check_window_count(max), Ok(()));
    let err = check_window_count(max + 1);
    let count = max + 1;
    assert_eq!(
        err,
        Err(IndexLimitError::TooManyJunctionWindows { count, max })
    );
    let text = err.map_or_else(|e| e.to_string(), |()| String::new());
    assert!(
        text.contains("GTF") && text.contains(&max.to_string()),
        "{text}"
    );
}

#[test]
fn reference_limit_errors_name_the_way_out() {
    use crate::aligner::{IndexLimitError, MAX_INDEX_CONTIGS};
    let (count, max) = (MAX_INDEX_CONTIGS + 1, MAX_INDEX_CONTIGS);
    let many = IndexLimitError::TooManyContigs { count, max }.to_string();
    assert!(
        many.contains("256 contigs") && many.contains("--primary-only"),
        "{many}"
    );
    let long = IndexLimitError::FlatCoordOverflow {
        contig: "chrBig".into(),
        next_offset: 4_000_000_000,
        max: 3_355_443_200,
    };
    let long = long.to_string();
    assert!(
        long.contains("chrBig") && long.contains("--primary-only"),
        "{long}"
    );
}
