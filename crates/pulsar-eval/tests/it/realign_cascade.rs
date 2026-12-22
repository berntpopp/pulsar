//! `H3` kernel: bucket cascade and single-query verification against the scalar DP oracle.

use pulsar_core::realign::{RealignTier, SplicedLocusTemplate};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_eval::kernels::realign_cascade::{
    BucketReadQuery, verify_bucket_cascade, verify_read_banded_edit_oracle, verify_single_query,
};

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
fn fuzz_ed_cascade_and_single_query_match_scalar_oracle() {
    let mut seed = 12_345u64;
    let mut rnd = |n: usize| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        usize::try_from((seed >> 33) % (n as u64)).unwrap_or(0)
    };
    let (mut bad_single, mut bad_casc) = (0usize, 0usize);
    for _ in 0..20_000 {
        let tpl_seq: Vec<u8> = (0..320).map(|_| b"ACGT"[rnd(4)]).collect();
        let tpl = SplicedLocusTemplate::from_ref_alt_ascii(&tpl_seq, &tpl_seq);
        let rlen = 60 + rnd(130);
        let st = 12 + rnd(320 - rlen - 24);
        let mut read = tpl_seq[st..st + rlen].to_vec();
        for _ in 0..rnd(6) {
            let pos = rnd(read.len());
            match rnd(3) {
                0 => read[pos] = b"ACGT"[rnd(4)],
                1 => {
                    read.remove(pos);
                }
                _ => read.insert(pos, b"ACGT"[rnd(4)]),
            }
        }
        read.truncate(192);
        let query = BucketReadQuery {
            read: PackedRead2Bit::from_ascii(&read, &vec![b'I'; read.len()]),
            stagger_offset: u16::try_from(st).unwrap_or(0),
        };
        let ora = verify_read_banded_edit_oracle(&tpl, &query, 10);
        let ed_s = verify_single_query(&tpl, &query, 2, 10).edit_distance;
        let ed_c = verify_bucket_cascade(&tpl, &[query; 8], 2, 10)[0].edit_distance;
        bad_single += usize::from(ed_s != ora && !(ora > 10 && ed_s > 10));
        bad_casc += usize::from(ed_c != ora && !(ora > 10 && ed_c > 10));
    }
    assert_eq!((bad_single, bad_casc), (0, 0));
}
