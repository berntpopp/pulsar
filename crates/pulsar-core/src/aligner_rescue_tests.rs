use super::{CoreContext, rescue_right_overhang};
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

#[test]
fn rescue_chains_annotated_5bp_middle_micro_exon() {
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x393);
    let mut s: Vec<u8> = (0..30_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // Exon 1 [10_000, 10_200), micro-exon 2 [15_000, 15_005) (5 bp), Exon 3 [20_000, 20_200).
    s[10_200..10_202].copy_from_slice(b"GT");
    s[14_998..15_000].copy_from_slice(b"AG");
    s[15_005..15_007].copy_from_slice(b"GT");
    s[19_998..20_000].copy_from_slice(b"AG");
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(10_000, 10_200), (15_000, 15_005), (20_000, 20_200)],
    };
    let index = VariantSplicedIndex::build(
        &[IndexContig {
            name: "c1".into(),
            seq: s.clone(),
        }],
        &[],
        &[tx],
    );
    let seq = [&s[10_140..10_200], &s[15_000..15_005], &s[20_000..20_035]].concat();
    let read = PackedRead2Bit::from_ascii(&seq, &vec![b'I'; seq.len()]);
    let mut err_words = [0u64; 3];
    for i in (0..seq.len()).filter(|&i| seq[i] != s[10_140 + i]) {
        err_words[i >> 6] |= 1 << (i & 63);
    }
    let cfg = AlignConfig::default();
    let ctx = CoreContext {
        chr: &index.chroms[0],
        read: &read,
        cfg: &cfg,
        chrom_id: 0,
        is_rc: false,
        diag: 10_140,
        err_words,
        alt_words: [0; 3],
        min_denovo_core: 32,
        far_scan: false,
        pair_sites: true,
        partner_bound: (0, usize::MAX),
    };
    let hit = rescue_right_overhang(&ctx, 0, 60).expect("micro-exon chained hit");
    assert_eq!((hit.junc.0, hit.junc.1), (10_200, 15_000));
    let (j2, _) = hit.chain.expect("chained second junction");
    assert_eq!((j2.donor_pos, j2.acceptor_pos), (15_005, 20_000));
}
