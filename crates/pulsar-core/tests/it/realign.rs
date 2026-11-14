mod tiled;

use pulsar_core::index::RefAltCacheBlock;
use pulsar_core::realign::{
    BucketReadQuery, RealignTier, SplicedLocusTemplate, discover_vcf_cryptic_splice_masks,
    verify_bucket_cascade, verify_read_banded_edit_oracle, verify_single_query,
};
use pulsar_core::seq::PackedRead2Bit;

type TestCase = (BucketReadQuery, u8, u8, bool);

fn make_test_template() -> (SplicedLocusTemplate, [u8; 320], [usize; 4]) {
    let tpl_ref = b"ACGTACGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCT\
                    CGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTA\
                    GCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCG\
                    TAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGAT\
                    CGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTA";
    let mut tpl_alt = *tpl_ref;
    let snp_sites = [22usize, 58, 105, 148];
    for &p in &snp_sites {
        tpl_alt[p] = match tpl_ref[p] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }
    let tpl = SplicedLocusTemplate::from_ref_alt_ascii(tpl_ref, &tpl_alt);
    (tpl, tpl_alt, snp_sites)
}

fn push_tier0_cases(tpl_alt: &[u8], snp_sites: &[usize], qual: &[u8], out: &mut Vec<TestCase>) {
    for s in 0..16u16 {
        let off = usize::from(s) * 3;
        let mut r_seq = tpl_alt[off..off + 150].to_vec();
        r_seq[17] = if r_seq[17] == b'A' { b'C' } else { b'A' };
        let expected_alts = snp_sites
            .iter()
            .filter(|&&p| p >= off && p < off + 150 && p != off + 17)
            .count();
        out.push((
            BucketReadQuery {
                read: PackedRead2Bit::from_ascii(&r_seq, qual),
                stagger_offset: s * 3,
            },
            1,
            u8::try_from(expected_alts).unwrap_or(0),
            true,
        ));
    }
}

fn push_indel_cases(tpl_alt: &[u8], qual: &[u8], out: &mut Vec<TestCase>) {
    for s in 0..16u16 {
        let off_u16 = s * 2 + 5;
        let off = usize::from(off_u16);
        let del_len_u8 = if s % 2 == 0 { 1u8 } else { 2u8 };
        let del_len = usize::from(del_len_u8);
        let mut r_seq = Vec::with_capacity(150);
        r_seq.extend_from_slice(&tpl_alt[off..off + 60]);
        r_seq.extend_from_slice(&tpl_alt[off + 60 + del_len..off + 150 + del_len]);
        out.push((
            BucketReadQuery {
                read: PackedRead2Bit::from_ascii(&r_seq, qual),
                stagger_offset: off_u16,
            },
            del_len_u8,
            0,
            false,
        ));
    }
    for s in 0..16u16 {
        let off_u16 = s * 2 + 8;
        let off = usize::from(off_u16);
        let mut r_seq = Vec::with_capacity(150);
        r_seq.extend_from_slice(&tpl_alt[off..off + 50]);
        r_seq.extend_from_slice(b"GG");
        r_seq.extend_from_slice(&tpl_alt[off + 50..off + 148]);
        r_seq[10] = if r_seq[10] == b'A' { b'C' } else { b'A' };
        r_seq[120] = if r_seq[120] == b'T' { b'G' } else { b'T' };
        out.push((
            BucketReadQuery {
                read: PackedRead2Bit::from_ascii(&r_seq, qual),
                stagger_offset: off_u16,
            },
            4,
            0,
            false,
        ));
    }
}

#[test]
fn avx512_abridged_cascade_absorbs_vcf_snps_and_matches_indel_dp_oracle() {
    let (tpl, tpl_alt, snp_sites) = make_test_template();
    let qual = vec![b'I'; 150];
    let mut cases = Vec::new();
    push_tier0_cases(&tpl_alt, &snp_sites, &qual, &mut cases);
    push_indel_cases(&tpl_alt, &qual, &mut cases);

    let raw_queries: Vec<BucketReadQuery> = cases.iter().map(|(q, _, _, _)| *q).collect();
    let results = verify_bucket_cascade(&tpl, &raw_queries, 2, 10);
    assert_eq!(results.len(), raw_queries.len());

    for (idx, ((q, max_expected, expected_alts, must_be_tier0), res)) in
        cases.iter().zip(&results).enumerate()
    {
        let oracle = verify_read_banded_edit_oracle(&tpl, q, 10);
        assert_eq!(res.edit_distance, oracle, "DP oracle mismatch at {idx}");
        assert!(res.edit_distance <= *max_expected);
        if *must_be_tier0 {
            assert_eq!(res.tier, RealignTier::Tier0HammingVcf);
            assert_eq!(res.vcf_alt_matches, *expected_alts);
        }
    }
}

#[test]
fn dual_bitplane_cryptic_splice_detector_finds_patient_vcf_created_gt_ag() {
    let mut ref_seq = [b'C'; 128];
    ref_seq[12] = b'A';
    ref_seq[13] = b'T';
    ref_seq[40] = b'A';
    ref_seq[41] = b'A';

    let mut alt_seq = ref_seq;
    alt_seq[12] = b'G'; // AT -> GT novel cryptic donor
    alt_seq[41] = b'G'; // AA -> AG novel cryptic acceptor

    let block = &RefAltCacheBlock::encode_ref_alt_slices(&ref_seq, &alt_seq)[0];
    let masks = discover_vcf_cryptic_splice_masks(block);

    assert_eq!((masks.novel_vcf_donor_gt[0] >> 12) & 1, 1);
    assert_eq!((masks.ref_donor_gt[0] >> 12) & 1, 0);
    assert_eq!((masks.novel_vcf_acceptor_ag[0] >> 40) & 1, 1);
    assert_eq!((masks.ref_acceptor_ag[0] >> 40) & 1, 0);
}

#[test]
fn n_runs_in_read_or_template_count_as_mismatches_across_tier0_wfa_and_myers() {
    let (mut tpl, tpl_alt, _) = make_test_template();
    let qual = vec![b'I'; 150];

    // 1. Read with 5 'N's at [20..25) (packed as 2-bit 'A' with hq_mask = 0) over an 'A'-rich locus
    let mut r_with_n = tpl_alt[0..150].to_vec();
    for b in &mut r_with_n[20..25] {
        *b = b'N';
    }
    let q_n = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r_with_n, &qual),
        stagger_offset: 0,
    };
    let oracle_n = verify_read_banded_edit_oracle(&tpl, &q_n, 10);
    assert_eq!(oracle_n, 5, "5 N bases in read must count as 5 edits");

    // Tier 0 with max_hamming = 5 must report edit_distance == 5 (not < 5 due to N=='A')
    let res_t0 = verify_bucket_cascade(&tpl, &[q_n], 5, 10);
    assert_eq!(res_t0[0].tier, RealignTier::Tier0HammingVcf);
    assert_eq!(res_t0[0].edit_distance, 5);

    // Tier 1A (Micro-WFA) and Tier 1B (Myers) when max_hamming = 1 forces fallback
    let res_t1 = verify_bucket_cascade(&tpl, &[q_n], 1, 10);
    assert_eq!(res_t1[0].edit_distance, 5);

    // 2. Reference template with 4 'N's at [40..44) (valid_mask = 0) against an all-'A' read segment
    let mut ref_with_n = tpl_alt;
    for b in &mut ref_with_n[40..44] {
        *b = b'N';
    }
    tpl = SplicedLocusTemplate::from_ref_alt_ascii(&ref_with_n, &ref_with_n);
    let mut r_a = tpl_alt[0..150].to_vec();
    for b in &mut r_a[40..44] {
        *b = b'A';
    }
    let q_tpl_n = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r_a, &qual),
        stagger_offset: 0,
    };
    let oracle_tpl_n = verify_read_banded_edit_oracle(&tpl, &q_tpl_n, 10);
    assert_eq!(
        oracle_tpl_n, 4,
        "4 N bases in template must not match 'A' in read"
    );
    let res_tpl_t0 = verify_bucket_cascade(&tpl, &[q_tpl_n], 4, 10);
    assert_eq!(res_tpl_t0[0].edit_distance, 4);
    let res_tpl_t1 = verify_bucket_cascade(&tpl, &[q_tpl_n], 1, 10);
    assert_eq!(res_tpl_t1[0].edit_distance, 4);
}

#[test]
fn tier0_short_last_word_terminal_error_band3_parity_and_matches_at_bounds() {
    let (tpl, tpl_alt, _) = make_test_template();
    assert!(!tpl.matches_at(320, 0, 0));
    assert!(!tpl.matches_at(1024, 0, 0));

    // m = 66 (m % 64 == 2, in 1..=7) with 1 error at index 65 (3' terminal base in word 1, bit 1):
    // must be recognized as a 3' terminal edge error and escalated out of Tier 0 when max_tier0_subs >= 1.
    let mut r66 = tpl_alt[10..76].to_vec();
    r66[65] = if r66[65] == b'A' { b'C' } else { b'A' };
    let q66 = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r66, &[b'I'; 66]),
        stagger_offset: 10,
    };
    let s66 = verify_single_query(&tpl, &q66, 2, 3);
    let c66 = verify_bucket_cascade(&tpl, &[q66], 2, 3)[0];
    assert_eq!(s66, c66);
    assert_eq!(s66.tier, RealignTier::Tier1AMicroWfa);
    assert_eq!(s66.edit_distance, 1);

    // band <= 3 with 4 substitutions (exceeding Micro-WFA k=3): verify_single_query and verify_bucket_cascade must agree.
    let mut r150 = tpl_alt[8..158].to_vec();
    for p in [20usize, 45, 70, 95] {
        r150[p] = if r150[p] == b'A' { b'C' } else { b'A' };
    }
    let q150 = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r150, &[b'I'; 150]),
        stagger_offset: 8,
    };
    let s_narrow = verify_single_query(&tpl, &q150, 1, 2);
    let c_narrow = verify_bucket_cascade(&tpl, &[q150], 1, 2)[0];
    assert_eq!(s_narrow, c_narrow);
    assert_eq!(s_narrow.edit_distance, 4);
}

#[test]
fn tiled_300bp_read_with_splice_junction_in_overlap_preserves_both_exons() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_200u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    // 181 bp of Exon 1 [169..350) + 119 bp of Exon 2 [600..719): junction at read offset 181 (inside 171..192 tile overlap)
    let spliced_300 = [&seq[169..350], &seq[600..719]].concat();
    assert_eq!(spliced_300.len(), 300);
    let aln = align_tiled_short_read(&idx, &spliced_300, &[b'I'; 300], &AlignConfig::default())
        .unwrap_or_else(|| unreachable!());
    assert_eq!((aln.span_cnt, aln.junc_cnt, aln.edit_distance), (2, 1, 0));
    assert_eq!((aln.spans[0].start, aln.spans[0].end), (169, 350));
    assert_eq!((aln.spans[1].start, aln.spans[1].end), (600, 719));
}

#[test]
fn tier0_5p_agagagaga_dinucleotide_repeat_with_interior_snv_stays_in_tier0() {
    let (_, mut tpl_seq, _) = make_test_template();
    tpl_seq[0..9].copy_from_slice(b"AGAGAGAGA");
    let tpl = SplicedLocusTemplate::from_ref_alt_ascii(&tpl_seq, &tpl_seq);
    let mut r_seq = tpl_seq[0..100].to_vec();
    r_seq[40] = if r_seq[40] == b'A' { b'C' } else { b'A' };
    let q = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r_seq, &[b'I'; 100]),
        stagger_offset: 0,
    };
    let single = verify_single_query(&tpl, &q, 2, 5);
    let batch = verify_bucket_cascade(&tpl, &[q; 8], 2, 5);
    assert_eq!(single.tier, RealignTier::Tier0HammingVcf);
    assert_eq!(single.edit_distance, 1);
    assert!(
        batch
            .iter()
            .all(|r| r.tier == RealignTier::Tier0HammingVcf && r.edit_distance == 1)
    );
}

#[test]
fn pe300_and_ultima400_split_and_align_spliced_end_to_end() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let (idx, cfg) = (
        VariantSplicedIndex::build(&ctg, &[], &txs),
        AlignConfig::default(),
    );
    let spliced_300 = [&seq[200..350], &seq[600..750]].concat();
    let aln = align_tiled_short_read(&idx, &spliced_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!((aln.span_cnt, aln.junc_cnt, aln.edit_distance), (2, 1, 0));
    assert_eq!((aln.r_end, aln.r_end_u16()), (255, 300));
    assert_eq!((aln.spans[0].start, aln.spans[0].end), (200, 350));
    assert_eq!((aln.spans[1].start, aln.spans[1].end), (600, 750));

    let del_300 = [&seq[600..870], &seq[871..901]].concat();
    let a_fwd = align_tiled_short_read(&idx, &del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_fwd.is_rc, a_fwd.r_end_u16(), a_fwd.indels_u16()),
        (false, 300, ([(272, 1), (0, 0)], 1))
    );
    let d1 = PackedRead2Bit::from_ascii(&del_300[..150], &[b'I'; 150]);
    let d2 = PackedRead2Bit::from_ascii(&del_300[150..], &[b'I'; 150]);
    let rc_seq = [d2.revcomp().to_ascii(), d1.revcomp().to_ascii()].concat();
    let a_rc = align_tiled_short_read(&idx, &rc_seq, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_rc.is_rc, a_rc.r_end_u16(), a_rc.indels_u16()),
        (true, 300, ([(272, 1), (0, 0)], 1))
    );

    let two_del_300 = [&seq[600..630], &seq[631..871], &seq[872..902]].concat();
    let a_two = align_tiled_short_read(&idx, &two_del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_two.indels_u16(), a_two.r_end_u16()),
        (([(30, 1), (271, 1)], 2), 300)
    );
    let ov_del_300 = [&seq[600..782], &seq[783..901]].concat();
    let m_ov = align_tiled_short_read(&idx, &ov_del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (m_ov.indels_u16(), m_ov.r_end_u16()),
        (([(183, 1), (0, 0)], 1), 300)
    );
}

#[test]
fn short_multi_indel_reads() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));
    let m_two = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(
            &[
                &seq[1000..1045],
                &[seq[1044]; 3],
                &seq[1045..1102],
                &seq[1107..1152],
            ]
            .concat(),
            &[b'I'; 150],
        ),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_two.start_pos(), m_two.end_pos(), m_two.indels()),
        (1000, 1152, ([(45, -3), (105, 5)], 2))
    );
}

#[test]
fn oversized_spliced_locus_template_len_clamps_without_oob_panic() {
    let (mut tpl, tpl_alt, _) = make_test_template();
    tpl.len = 400; // #152: public len > MAX_TEMPLATE_LEN (320) must be clamped by valid_len()
    assert_eq!(tpl.valid_len(), 320);

    let q_t0 = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&tpl_alt[200..320], &[b'I'; 120]),
        stagger_offset: 200,
    };
    assert_eq!(verify_read_banded_edit_oracle(&tpl, &q_t0, 10), 0);
    assert_eq!(verify_single_query(&tpl, &q_t0, 2, 10).edit_distance, 0);
    assert_eq!(
        verify_bucket_cascade(&tpl, &[q_t0; 8], 2, 10)[0].edit_distance,
        0
    );

    // Also test Tier 1A / Tier 1B path near the 320-bp end when tpl.len == 400
    let mut r_del = Vec::with_capacity(120);
    r_del.extend_from_slice(&tpl_alt[195..255]);
    r_del.extend_from_slice(&tpl_alt[256..316]);
    let q_t1 = BucketReadQuery {
        read: PackedRead2Bit::from_ascii(&r_del, &[b'I'; 120]),
        stagger_offset: 195,
    };
    let ora = verify_read_banded_edit_oracle(&tpl, &q_t1, 10);
    let s1 = verify_single_query(&tpl, &q_t1, 0, 10);
    let c1 = verify_bucket_cascade(&tpl, &[q_t1; 8], 0, 10)[0];
    assert_eq!((ora, s1.edit_distance, c1.edit_distance), (1, 1, 1));
}

#[test]
fn tiled_short_read_overlap_indel_dedup_unmappable_tile0_and_195bp_tail() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::{align_tiled_short_read, dedup_overlap_u8};
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    assert_eq!(dedup_overlap_u8(1, 1, 21, 129), 2);
    assert_eq!(dedup_overlap_u8(1, 1, 189, 192), 1);

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let (idx, cfg) = (
        VariantSplicedIndex::build(&ctg, &[], &txs),
        AlignConfig::default(),
    );

    // #202: 250 bp read with 1 bp deletion in the tile overlap (183) must report r_end_u16() == 250
    let ov_del_250 = [&seq[600..782], &seq[783..851]].concat();
    assert_eq!(ov_del_250.len(), 250);
    let m250 = align_tiled_short_read(&idx, &ov_del_250, &[b'I'; 250], &cfg).unwrap();
    assert_eq!((m250.indels_u16().0[0], m250.r_end_u16()), ((183, 1), 250));

    // #204: 300 bp read where first 180 bp are N's (Tile 0 unmappable) and Tile 1 maps cleanly
    let mut unmap_t0 = vec![b'N'; 180];
    unmap_t0.extend_from_slice(&seq[780..900]);
    let m_t1 = align_tiled_short_read(&idx, &unmap_t0, &[b'I'; 300], &cfg).unwrap();
    assert!(m_t1.r_start >= 108);
    assert_eq!(m_t1.r_end_u16(), 300);
    assert_eq!(u16::from(m_t1.soft_clipped), u16::from(m_t1.r_start));

    // #204: 400 bp reverse-strand (3-tile) spliced read aligns full-length with r_start == 0, r_end_u16() == 400
    let fwd_400 = [&seq[150..350], &seq[600..800]].concat();
    let rc_400: Vec<u8> = fwd_400
        .iter()
        .rev()
        .map(|&b| b"TGAC"[((b >> 1) & 3) as usize])
        .collect();
    let m400 = align_tiled_short_read(&idx, &rc_400, &[b'I'; 400], &cfg).unwrap();
    assert_eq!((m400.is_rc, m400.r_start, m400.r_end_u16()), (true, 0, 400));
    assert_eq!(m400.soft_clipped, 0);

    // #205: 195 bp read with a mismatch near the 3' end (pos 190) aligns full-length with edit_distance == 1
    let mut r195 = seq[600..795].to_vec();
    r195[190] = if r195[190] == b'A' { b'C' } else { b'A' };
    let m195 = align_tiled_short_read(&idx, &r195, &[b'I'; 195], &cfg).unwrap();
    assert_eq!(
        (m195.r_start, m195.r_end_u16(), m195.edit_distance),
        (0, 195, 1)
    );
    assert_eq!(m195.soft_clipped, 0);
}

#[test]
fn local_indel_5p_insertion_and_3p_short_tail_probe() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &[] as &[IndexTranscript]);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));

    // #206a: 5' insertion of 6 bp at read pos 22 (with 4-bp 3' soft-clip so banded full-read solver defers to 5' probe)
    let r_ins5 = [&seq[1006..1028], b"ACGTAC", &seq[1028..1146], b"NNNN"].concat();
    assert_eq!(r_ins5.len(), 150);
    let m_ins5 = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_ins5, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_ins5.r_start, m_ins5.r_end, m_ins5.indel_delta),
        (0, 146, -6)
    );

    // #206b: 3' 12-bp deletion when m - r1 == 12 (read pos 138 in a 150 bp read)
    let r_del3 = [&seq[1000..1138], &seq[1150..1162]].concat();
    assert_eq!(r_del3.len(), 150);
    let m_del3 = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_del3, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_del3.r_start, m_del3.r_end, m_del3.indel_delta),
        (0, 150, 12)
    );
}

#[test]
fn spliced_terminal_overhang_bridge_threshold_and_best_shift() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;

    let mut seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    (seq[350], seq[351], seq[598], seq[599]) = (b'G', b'T', b'A', b'G');
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &[] as &[IndexTranscript]);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));

    // #207: 4-bp random terminal overhang on a de novo spliced read is NOT bridged into a false indel,
    // while a 12-bp terminal overhang with a real 2-bp deletion IS bridged.
    let r_overhang = [b"TTTT".as_slice(), &seq[280..350], &seq[600..676]].concat();
    let m_overhang = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_overhang, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (
            m_overhang.junc_cnt,
            m_overhang.indel_delta,
            m_overhang.r_start
        ),
        (1, 0, 4)
    );

    let r_bridged = [&seq[268..280], &seq[282..350], &seq[600..670]].concat();
    let m_bridged = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_bridged, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_bridged.junc_cnt, m_bridged.indel_delta, m_bridged.r_start),
        (1, 2, 0)
    );
}

/// H11 PE250 `CTRL_04:R9726234` (R1): its first 192-bp tile is rescued onto the annotated junction
/// with a 10-bp deletion already in span 0. The splice-indel bridge assumed an ungapped span 0, put
/// the junction at read position 197 of a 192-bp tile and indexed past the error bitplane (panic).
/// Reference: `GRCh38` `chr1:32,669,101-32,669,700`; exons from GENCODE v46 `ENST00000414241`.
#[test]
fn tiled_250bp_read_with_deletion_before_annotated_junction_does_not_panic() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::splicing::SpliceStrand;

    let seq = [
        "GGGTCAGTTGCTGATGATCAGAAACTTATGATGTGAGTAGAATCCATTCAGAGTTTCTAAATATCTTGTCTAAGTTTTATGTTTAGTCAC",
        "CATTTCAAGGTTTTTTTCCTTTGTTTTTTTTTCACTGAAGTTGGGATACTCGTTCAAACAATACTTCCAAACCAAGCCACTCAGTTGATG",
        "CTCACACTGCTGAAGTGAACTGCCTTTCTTTCAATCCTTATAGTGAGTTCATTCTTGCCACAGGATCAGCTGACAAGGTCAGTTTCGTTT",
        "ATTTTAATAGAAAACATAATTTCTCTAGGTTTTTTTGAATTGCAGAGATATTTTACTTACAGTATTTTTTTTTTCTTAAAAAATTGATTA",
        "CTCTTGCTTTTCTTTTTGTACATAGACTGTTGCCTTGTGGGATCTGAGAAATCTGAAACTTAAGTTGCATTCCTTTGAGTCACATAAGGA",
        "TGAAATATTCCAGGTAAGAGAAACTAATGCTACTATTTTGTTTGTTTTAAGAAAAACCTGCTGGGCGCGGTCGCTCACGCCTGTAATCCC",
        "AGCACTTTGGGAGGCTGAAGCGGGCGGATCACAAGGTCAGGAGATCGAGACCATCCTGGC",
    ]
    .concat();
    let read = [
        "ACAGTCTTGTCAGCAGATCCTGTGGCAAGAATGAACTCACTATAAGGATTGAAAGAGAGGCAGCAGTGTGAGCGTCGCTTCAGCAGTGTG",
        "AGCGTCAACTGAATGGCTTGGTTTGGAAGCACTGTGTGAACAAGTACCCCAAATCATAAGTTTCTGATCACCAGCAACTGACCCAAACAG",
        "AGACTCATGGAGCAGATGCCAGGAAACATCTACTACTGCTGTATGCCCTGTAAACACGGTCTTCACATCC",
    ]
    .concat();
    let qual = [
        "@@A??@7@A@D3A@DC?<?ED>FFFFFEDFDC=A=@ADE8DDH@AFGE8FIEEE>@AGA<EIFIFA?8:>CGE;<=/ACB?F2AEDH:GG",
        "FEHHIGE@GGD5?GIIIG@@:C@;;<:=DB9@II:>IEDC<;CDBDHC<GFA/-,=GEGH=9@:=E@@FHDF>HH;C0<BFF#;DEE<?=",
        "CHDFHDF@DD?9;##87<>DFHFCEB>:BAAB7#/>C;DADDD>E=:#)7.<7<(>$:=;#<B,;=:>?3",
    ]
    .concat();
    let ctg = IndexContig {
        name: "w1".into(),
        seq: seq.into_bytes(),
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(130, 257), (385, 463)],
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let aln = align_tiled_short_read(
        &idx,
        read.as_bytes(),
        qual.as_bytes(),
        &AlignConfig::default(),
    );
    // The read belongs to chr6 (truth); here it may stay unmapped, but it must not panic.
    assert!(aln.is_none_or(|m| m.r_end_u16() <= 250));
}
