//! End-to-end paralog splicing tests (`#408`): `NH>1` novel paralog splice retention + `ambiguous`
//! counting, zero-hot-loop `finalize_summary` paralog partner pooling (`SMN1_I5`/`SMN2_I5`), and
//! Exon-7 `c.840C>T` unmerged safety (`SMN1_I6`/`SMN1_I7`).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::aligner::{
    AlignConfig, IndexContig, IndexTranscript, PairedStreamState, VariantSplicedIndex,
};
use crate::seq::PackedRead2Bit;
use crate::splicing::{Fraser2JaccardRow, PackedJunctionKey, SpliceStrand};

struct SmnFixture {
    chr5: Vec<u8>,
    smn1_ex: Vec<(u32, u32)>,
    smn2_ex: Vec<(u32, u32)>,
    index: VariantSplicedIndex,
}

fn build_smn_locus(rng: &mut ChaCha8Rng) -> (Vec<u8>, Vec<(usize, usize)>) {
    let exon_lens = [180usize, 150, 200, 160, 140, 180, 54, 240];
    let intron_lens = [600usize, 700, 650, 750, 550, 800, 600];
    let mut rand_dna =
        |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect() };
    let (mut dna, mut rel_ex) = (Vec::new(), Vec::new());
    for (i, &el) in exon_lens.iter().enumerate() {
        let s = dna.len();
        dna.extend_from_slice(&rand_dna(el));
        rel_ex.push((s, s + el));
        if let Some(&il) = intron_lens.get(i) {
            let is = dna.len();
            dna.extend_from_slice(&rand_dna(il));
            dna[is..is + 2].copy_from_slice(b"GT");
            dna[is + il - 2..is + il].copy_from_slice(b"AG");
            if i == 3 {
                // Cryptic +30 bp GT donor inside Intron 4.
                dna[is + 30..is + 32].copy_from_slice(b"GT");
            }
        }
    }
    (dna, rel_ex)
}

/// Synthetic `SMN1`/`SMN2` locus matching `pulsar-sim` (`E1-E6` & `I1-I6` 100% identical,
/// `c.840C>T` at +5 0-based into 54 bp E7, E8 SNP at +100, cryptic GT donor at +30 into I4).
fn build_smn_fixture() -> SmnFixture {
    let mut rng = ChaCha8Rng::seed_from_u64(408);
    let (mut smn1_dna, rel_ex) = build_smn_locus(&mut rng);
    let (c840, e8_snp) = (rel_ex[6].0 + 5, rel_ex[7].0 + 100);
    (smn1_dna[c840], smn1_dna[e8_snp]) = (b'C', b'G');
    let mut smn2_dna = smn1_dna.clone();
    (smn2_dna[c840], smn2_dna[e8_snp]) = (b'T', b'A');

    let mut rand_dna =
        |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect() };
    let mut chr5 = rand_dna(1_000);
    let off1 = chr5.len();
    chr5.extend_from_slice(&smn1_dna);
    chr5.extend_from_slice(&rand_dna(3_000));
    let off2 = chr5.len();
    chr5.extend_from_slice(&smn2_dna);
    chr5.extend_from_slice(&rand_dna(1_000));

    let shift = |off: usize| -> Vec<(u32, u32)> {
        rel_ex
            .iter()
            .map(|&(s, e)| {
                (
                    u32::try_from(s + off).expect("u32"),
                    u32::try_from(e + off).expect("u32"),
                )
            })
            .collect()
    };
    let (smn1_ex, smn2_ex) = (shift(off1), shift(off2));
    let mut smn2_skip = smn2_ex.clone();
    smn2_skip.remove(6);
    let txs: Vec<IndexTranscript> = [smn1_ex.clone(), smn2_ex.clone(), smn2_skip]
        .into_iter()
        .map(|exons| IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons,
        })
        .collect();
    let index = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr5".into(),
            seq: chr5.clone(),
        }],
        &[],
        &txs,
    );
    SmnFixture {
        chr5,
        smn1_ex,
        smn2_ex,
        index,
    }
}

fn splice_seq(chr: &[u8], exons: &[(u32, u32)]) -> Vec<u8> {
    exons
        .iter()
        .flat_map(|&(s, e)| chr[s as usize..e as usize].iter().copied())
        .collect()
}

fn align_pairs(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
) -> Vec<Fraser2JaccardRow> {
    let cfg = AlignConfig::default();
    let mut st = PairedStreamState::new(&cfg);
    let mut mates = Vec::new();
    st.align_and_record_chunk(index, pairs, &cfg, &mut mates);
    st.finish(index, &cfg).jaccard_rows
}

fn mk_pair(mrna: &[u8], r1_at: usize, r2_at: usize) -> (PackedRead2Bit, PackedRead2Bit) {
    let q = [b'I'; 120];
    (
        PackedRead2Bit::from_ascii(&mrna[r1_at..r1_at + 120], &q),
        PackedRead2Bit::from_ascii(&mrna[r2_at..r2_at + 120], &q).revcomp(),
    )
}

#[test]
fn nh2_novel_smn1_e3_skip_and_i4_cryptic_enter_fraser_as_ambiguous() {
    let fx = build_smn_fixture();
    // 1. Novel Exon-3 skip on SMN1 (E2 -> E4, NH=2 identical to SMN2).
    let mut e3_skip_ex = fx.smn1_ex.clone();
    e3_skip_ex.remove(2);
    let skip_mrna = splice_seq(&fx.chr5, &e3_skip_ex);
    // E1=180, E2=150 => E2/E4 boundary at offset 330 in skip_mrna.
    let mut pairs = Vec::new();
    for step in (0..10usize).map(|i| i * 6) {
        pairs.push(mk_pair(&skip_mrna, 250 + step, 370 + step));
    }
    // 2. Novel Intron-4 cryptic +30 bp donor on SMN1 (E4 extended by +30 bp -> E5, NH=2).
    let mut i4_cryp_ex = fx.smn1_ex.clone();
    i4_cryp_ex[3].1 += 30;
    let cryp_mrna = splice_seq(&fx.chr5, &i4_cryp_ex);
    // E1..E4+30 = 180+150+200+190 = 720 => cryptic junction at offset 720.
    for step in (0..10usize).map(|i| i * 6) {
        pairs.push(mk_pair(&cryp_mrna, 640 + step, 760 + step));
    }

    let rows = align_pairs(&fx.index, &pairs);
    let find = |d: u32, a: u32| {
        rows.iter()
            .find(|r| r.key.donor_pos() == d && r.key.acceptor_pos() == a)
    };
    let e3_row = find(fx.smn1_ex[1].1, fx.smn1_ex[3].0).expect("SMN1_E3skip_NOVEL retained");
    assert_eq!(e3_row.split_count, 10);
    assert_eq!(e3_row.ambiguous_split, 10, "counted as ambiguous");

    let i4_row = find(fx.smn1_ex[3].1 + 30, fx.smn1_ex[4].0).expect("SMN1_I4cryp_NOVEL retained");
    assert_eq!(i4_row.split_count, 10);
    assert_eq!(i4_row.ambiguous_split, 10, "counted as ambiguous");
}

#[test]
fn finalize_summary_pools_smn_i5_without_merging_exon7_i6_or_i7() {
    let fx = build_smn_fixture();
    let smn1_mrna = splice_seq(&fx.chr5, &fx.smn1_ex);
    let smn2_mrna = splice_seq(&fx.chr5, &fx.smn2_ex);
    // Offsets in full 8-exon mRNA:
    // E1(0..180) E2(180..330) E3(330..530) E4(530..690) E5(690..830) E6(830..1010) E7(1010..1064) E8(1064..1304)
    // I5 boundary = 830; I6 boundary = 1010; I7 boundary = 1064; c.840C>T at 1015.
    let mut pairs = Vec::new();
    // 16 ambiguous pairs crossing I5 (both mates in identical E4-E6 -> NH=2 on SMN1_I5).
    for i in 0..16usize {
        pairs.push(mk_pair(&smn1_mrna, 760 + (i % 8) * 3, 845 + (i % 8) * 3));
    }
    // 4 mate-rescued SMN2_I5 pairs: R1 crosses I5 (770..890), R2 covers c.840C>T at 1015 (970..1090).
    for i in 0..4usize {
        pairs.push(mk_pair(&smn2_mrna, 770 + i * 3, 970 + i * 3));
    }
    // 12 unique SMN1_I6 + SMN1_I7 pairs covering c.840C>T, and 12 unique SMN2_I6 + SMN2_I7 pairs.
    for i in 0..12usize {
        pairs.push(mk_pair(&smn1_mrna, 945 + (i % 6) * 3, 1020 + (i % 6) * 3));
        pairs.push(mk_pair(&smn2_mrna, 945 + (i % 6) * 3, 1020 + (i % 6) * 3));
    }

    let rows = align_pairs(&fx.index, &pairs);
    let key_of = |ex: &[(u32, u32)], i: usize| {
        PackedJunctionKey::new(0, ex[i].1, ex[i + 1].0, SpliceStrand::Forward).expect("key")
    };
    let get = |k| rows.iter().find(|r| r.key == k);

    // I5: SMN2_I5 mate-rescued reads must be pooled into canonical SMN1_I5.
    let smn1_i5 = get(key_of(&fx.smn1_ex, 4)).expect("pooled SMN1_I5");
    assert!(
        get(key_of(&fx.smn2_ex, 4)).is_none(),
        "SMN2_I5 must be pooled into SMN1_I5"
    );
    assert_eq!(smn1_i5.split_count, 20);
    assert_eq!(smn1_i5.ambiguous_split, 16);

    // I6 and I7: c.840C>T keeps SMN1 and SMN2 strictly UNMERGED!
    // (The 4 mate-rescued SMN2_I5 R2 mates at 970..1090 also cross SMN2_I6 & SMN2_I7 => 12 + 4 = 16.)
    let smn1_i6 = get(key_of(&fx.smn1_ex, 5)).expect("SMN1_I6 unmerged");
    let smn2_i6 = get(key_of(&fx.smn2_ex, 5)).expect("SMN2_I6 unmerged");
    assert_eq!((smn1_i6.split_count, smn2_i6.split_count), (12, 16));
    assert!(smn1_i6.ambiguous_split * 2 < smn1_i6.split_count);

    let smn1_i7 = get(key_of(&fx.smn1_ex, 6)).expect("SMN1_I7 unmerged");
    let smn2_i7 = get(key_of(&fx.smn2_ex, 6)).expect("SMN2_I7 unmerged");
    assert_eq!((smn1_i7.split_count, smn2_i7.split_count), (12, 16));
    assert!(smn1_i7.ambiguous_split * 2 < smn1_i7.split_count);
}

#[test]
fn pool_paralog_rows_shares_absorbed_donor_splits_across_sibling_and_paired_groups() {
    let fx = build_smn_fixture();
    let k = |d, a| PackedJunctionKey::new(0, d, a, SpliceStrand::Forward).expect("key");
    let mk = |key, split, ambig| Fraser2JaccardRow {
        key,
        split_count: split,
        ambiguous_split: ambig,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: split,
        acceptor_split_sum: split,
        unsplit_donor: 0,
        unsplit_acceptor: 0,
        jaccard: 1.0,
    };
    // Two paralog groups sharing SMN1/SMN2 E2 donor: I2 (E2->E3) and E3skip (E2->E4),
    // plus an unpooled cryptic junction sitting at SMN2's absorbed E2 donor.
    let (i2_1, i2_2) = (
        k(fx.smn1_ex[1].1, fx.smn1_ex[2].0),
        k(fx.smn2_ex[1].1, fx.smn2_ex[2].0),
    );
    let (sk_1, sk_2) = (
        k(fx.smn1_ex[1].1, fx.smn1_ex[3].0),
        k(fx.smn2_ex[1].1, fx.smn2_ex[3].0),
    );
    let smn2_sib = k(fx.smn2_ex[1].1, fx.smn2_ex[2].0 + 40);
    let mut rows = vec![
        mk(i2_1, 80, 75),
        mk(sk_1, 40, 35),
        mk(i2_2, 20, 0),
        mk(smn2_sib, 25, 0),
        mk(sk_2, 10, 0),
    ];
    rows.sort_unstable_by_key(|r| r.key);
    crate::junction_learn::pool_paralog_rows(&fx.index.chroms, &mut rows, 0.1);
    let find = |key| rows.iter().find(|r| r.key == key).expect("present");
    let (r_i2, r_sk, r_sib) = (find(i2_1), find(sk_1), find(smn2_sib));
    assert_eq!(r_i2.donor_split_sum, 175);
    assert_eq!(r_sk.donor_split_sum, 175);
    assert_eq!(r_sib.donor_split_sum, 175);
    assert!(r_sib.jaccard < 0.20, "sibling J={}", r_sib.jaccard);
}
