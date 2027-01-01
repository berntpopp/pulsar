use super::{CoreContext, rescue_left_overhang, rescue_right_overhang};
use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_verify::{GenomicCand, verify_genomic_candidate};
use crate::seq::PackedRead2Bit;
use crate::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};

/// `#365`: annotated intron `[20_000, 30_000)`; the read splices 6 bp downstream inside a 6-mer
/// tandem repeat, so the annotated acceptor explains its 14 bp overhang with 1 mismatch.
fn right_junction(cfg: &AlignConfig) -> Option<(u32, u32)> {
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x365);
    let mut s: Vec<u8> = (0..40_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    s[20_000..20_006].copy_from_slice(b"GTAAGT");
    s[29_994..30_000].copy_from_slice(b"TTTCAG");
    for k in 0..4 {
        s[30_000 + 6 * k..30_006 + 6 * k].copy_from_slice(b"TCCTAG");
    }
    s[30_001] = b'G';
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(19_000, 20_000), (30_000, 31_000)],
    };
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let index = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let seq = [&s[19_938..20_000], &s[30_006..30_020]].concat();
    let read = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
    let mut err_words = [0u64; 3];
    for i in (0..seq.len()).filter(|&i| seq[i] != s[19_938 + i]) {
        err_words[i >> 6] |= 1 << (i & 63);
    }
    let ctx = CoreContext {
        chr: index.chroms.first()?,
        read: &read,
        cfg,
        chrom_id: 0,
        is_rc: false,
        diag: 19_938,
        err_words,
        alt_words: [0; 3],
        min_denovo_core: 32,
        far_scan: false,
        pair_sites: true,
        partner_bound: (0, usize::MAX),
        exact_only: false,
    };
    rescue_right_overhang(&ctx, 0, 62).map(|h| (h.junc.0, h.junc.1))
}

#[test]
fn exact_annot_searches_de_novo_past_a_one_edit_annotated_hit() {
    let mut cfg = AlignConfig::default();
    assert_eq!(right_junction(&cfg), Some((20_000, 30_006)));
    cfg.junction.exact_annot = false;
    assert_eq!(right_junction(&cfg), Some((20_000, 30_000)));
}

fn make_ctx<'a>(
    chr: &'a crate::aligner::IndexedChrom,
    read: &'a PackedRead2Bit,
    cfg: &'a AlignConfig,
    seq: &[u8],
    diag: i64,
) -> CoreContext<'a> {
    let mut err_words = [0u64; 3];
    for i in (0..seq.len()).filter(|&i| {
        let g = usize::try_from(diag + i64::try_from(i).unwrap_or(0)).unwrap_or(usize::MAX);
        chr.ref_seq.get(g).is_none_or(|&b| seq[i] != b)
    }) {
        err_words[i >> 6] |= 1 << (i & 63);
    }
    CoreContext {
        chr,
        read,
        cfg,
        chrom_id: 0,
        is_rc: false,
        diag,
        err_words,
        alt_words: [0; 3],
        min_denovo_core: 32,
        far_scan: false,
        pair_sites: true,
        partner_bound: (0, usize::MAX),
        exact_only: false,
    }
}

#[test]
fn rescue_chains_annotated_3bp_to_5bp_middle_micro_exons_both_sides() {
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x393);
    let base: Vec<u8> = (0..30_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let cfg = AlignConfig::default();
    for micro_len in [3usize, 4, 5] {
        let mut s = base.clone();
        let m_end = 15_000 + micro_len;
        s[10_200..10_202].copy_from_slice(b"GT");
        s[14_998..15_000].copy_from_slice(b"AG");
        s[m_end..m_end + 2].copy_from_slice(b"GT");
        s[19_998..20_000].copy_from_slice(b"AG");
        // Guarantee intronic bases immediately flanking the micro-exon mismatch the outer exons.
        s[20_000] = if s[m_end] == b'A' { b'C' } else { b'A' };
        s[10_199] = if s[14_999] == b'T' { b'C' } else { b'T' };
        let m_end_u32 = u32::try_from(m_end).unwrap_or(0);
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(10_000, 10_200), (15_000, m_end_u32), (20_000, 20_200)],
        };
        let index = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: s.clone(),
            }],
            &[],
            &[tx],
        );
        // Right overhang: core in exon 1, overhang spans micro-exon into exon 3.
        let r_seq = [&s[10_140..10_200], &s[15_000..m_end], &s[20_000..20_035]].concat();
        let r_read = PackedRead2Bit::from_ascii(&r_seq, &vec![b'I'; r_seq.len()]);
        let r_ctx = make_ctx(&index.chroms[0], &r_read, &cfg, &r_seq, 10_140);
        let r_hit = rescue_right_overhang(&r_ctx, 0, 60).expect("right micro-exon hit");
        assert_eq!((r_hit.junc.0, r_hit.junc.1), (10_200, 15_000));
        let (j2, _) = r_hit.chain.expect("right chained 2nd junction");
        assert_eq!((j2.donor_pos, j2.acceptor_pos), (m_end_u32, 20_000));

        // Left overhang: core in exon 3, overhang spans micro-exon back into exon 1.
        let l_seq = [&s[10_165..10_200], &s[15_000..m_end], &s[20_000..20_060]].concat();
        let l_core_l = 35 + micro_len;
        let l_read = PackedRead2Bit::from_ascii(&l_seq, &vec![b'I'; l_seq.len()]);
        let l_diag = 20_000i64 - i64::try_from(l_core_l).unwrap_or(0);
        let l_ctx = make_ctx(&index.chroms[0], &l_read, &cfg, &l_seq, l_diag);
        let l_hit = rescue_left_overhang(&l_ctx, l_core_l, l_seq.len()).expect("left micro-exon");
        assert_eq!((l_hit.junc.0, l_hit.junc.1), (m_end_u32, 20_000));
        let (j0, _) = l_hit.chain.expect("left chained 2nd junction");
        assert_eq!((j0.donor_pos, j0.acceptor_pos), (10_200, 15_000));
    }
}

/// #407 T2: High-error de novo overhang (error in 1st 10-mer + extra overhang errors -> 2-3 total
/// overhang edits) rescues via fallback 2nd 10-mer strictly when `core_edits > 0`, and skips it
/// when `core_edits == 0`.
#[test]
fn high_error_overhang_uses_fallback_second_10mer_only_when_core_has_edits() {
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x407);
    let mut s: Vec<u8> = (0..30_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    s[10_200..10_202].copy_from_slice(b"GT");
    s[14_998..15_000].copy_from_slice(b"AG");
    let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let index = VariantSplicedIndex::build(
        &[IndexContig {
            name: "c1".into(),
            seq: s.clone(),
        }],
        &[],
        &[],
    );
    let cfg = AlignConfig::default();

    // Right overhang (45 bp): errors at +3 (inside 1st 10-mer), +25, +38 (3 overhang edits).
    let mut r_seq = [&s[10_140..10_200], &s[15_000..15_045]].concat();
    for p in [63, 85, 98] {
        r_seq[p] = flip(r_seq[p]);
    }
    // With core_edits == 0: fallback 2nd 10-mer is gated off -> no rescue.
    let r_clean = PackedRead2Bit::from_ascii(&r_seq, &vec![b'I'; r_seq.len()]);
    let ctx_clean = make_ctx(&index.chroms[0], &r_clean, &cfg, &r_seq, 10_140);
    assert!(rescue_right_overhang(&ctx_clean, 0, 60).is_none());
    // With core_edits == 1 (base 20 mutated): fallback 2nd 10-mer rescues (10_200, 15_000)!
    r_seq[20] = flip(r_seq[20]);
    let r_err = PackedRead2Bit::from_ascii(&r_seq, &vec![b'I'; r_seq.len()]);
    let ctx_err = make_ctx(&index.chroms[0], &r_err, &cfg, &r_seq, 10_140);
    let r_hit = rescue_right_overhang(&ctx_err, 0, 60).expect("right high-err rescue");
    assert_eq!(
        (r_hit.junc.0, r_hit.junc.1, r_hit.edits),
        (10_200, 15_000, 3)
    );

    // Left overhang (45 bp): errors at -4 (inside 1st 10-mer), -24, -36 (3 overhang edits) + 1 core edit.
    let mut l_seq = [&s[10_155..10_200], &s[15_000..15_060]].concat();
    for p in [41, 21, 9, 75] {
        l_seq[p] = flip(l_seq[p]);
    }
    let l_err = PackedRead2Bit::from_ascii(&l_seq, &vec![b'I'; l_seq.len()]);
    let ctx_l = make_ctx(&index.chroms[0], &l_err, &cfg, &l_seq, 15_000 - 45);
    let l_hit = rescue_left_overhang(&ctx_l, 45, l_seq.len()).expect("left high-err rescue");
    assert_eq!(
        (l_hit.junc.0, l_hit.junc.1, l_hit.edits),
        (10_200, 15_000, 3)
    );
}

/// Exons A-B-C-D with one annotated junction per transcript. Without a spliced copy of B-C-D behind
/// them the read is exact; with one, the search prefers the copy, which costs an edit. `exact_only`
/// must not report an exact placement that the full search does not find.
#[test]
fn exact_only_finds_an_exact_placement_only_if_the_full_search_does() {
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(429);
    let mut s: Vec<u8> = (0..8_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let exons = [
        (1_000, 1_100),
        (1_500, 1_530),
        (2_000, 2_020),
        (2_500, 2_600),
    ];
    for w in exons.windows(2) {
        s[w[0].1..w[0].1 + 6].copy_from_slice(b"GTAAGT");
        s[w[1].0 - 6..w[1].0].copy_from_slice(b"TTTCAG");
    }
    let mrna: Vec<u8> = exons.iter().flat_map(|e| &s[e.0..e.1]).copied().collect();
    let read = PackedRead2Bit::from_ascii(&mrna[60..200], &[b'I'; 140]);
    let site = |p: usize| u32::try_from(p).unwrap();
    let txs: Vec<_> = (exons.windows(2))
        .map(|w| IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: w.iter().map(|e| (site(e.0), site(e.1))).collect(),
        })
        .collect();
    let cfg = AlignConfig::default();
    for copy in [false, true] {
        if copy {
            s[4_994..5_000].copy_from_slice(b"TTTCAG");
            s[5_000..5_150].copy_from_slice(&mrna[100..]);
        }
        let (name, seq) = ("c1".into(), s.clone());
        let index = VariantSplicedIndex::build(&[IndexContig { name, seq }], &[], &txs);
        for exact_only in [false, true] {
            let cand = GenomicCand {
                exact_only,
                ..GenomicCand::new(0, false, (1_060, 0), (1_060, 0))
            };
            let found = verify_genomic_candidate(&index, &read, cand, &cfg);
            let exact = found.is_some_and(|m| m.edit_distance == 0);
            assert_eq!(exact, !copy, "copy {copy}, exact_only {exact_only}");
        }
    }
}
