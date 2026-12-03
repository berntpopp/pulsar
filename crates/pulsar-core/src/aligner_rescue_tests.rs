use super::{CoreContext, rescue_left_overhang, rescue_right_overhang};
use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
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
