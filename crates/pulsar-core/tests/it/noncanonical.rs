//! Variant-created (REF-non-canonical) splice junctions without a VCF: STAR-like strict admission.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, VariantSplicedIndex, align_pair_mates, align_paired_batch,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

type Pair = (PackedRead2Bit, PackedRead2Bit);

/// Donor-gain (`d`, REF `AT`, carrier `GT`), weak half-canonical decoy, and fully non-canonical decoy.
const GAIN: (usize, usize) = (4_000, 6_000);
const WEAK: (usize, usize) = (8_000, 9_500);
const NONE: (usize, usize) = (11_000, 12_500);

fn reference() -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4E43_4A55_4E43);
    let mut s: Vec<u8> = (0..15_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for ((d, a), don, acc) in [
        (GAIN, b"AT", b"AG"),
        (WEAK, b"TT", b"AG"),
        (NONE, b"CA", b"TT"),
    ] {
        // Unambiguous breakpoints: exon-end/intron-end and intron-start/exon-start bases differ.
        (s[d - 1], s[a]) = (b'C', b'C');
        s[d..d + 2].copy_from_slice(don);
        s[a - 2..a].copy_from_slice(acc);
    }
    s
}

fn index(seq: &[u8], snps: &[IndexSnp]) -> VariantSplicedIndex {
    let ctg = IndexContig {
        name: "c1".into(),
        seq: seq.to_vec(),
    };
    VariantSplicedIndex::build(&[ctg], snps, &[])
}

fn split_pairs(s: &[u8], (d, a): (usize, usize), left_lens: &[usize]) -> Vec<Pair> {
    let q = [b'I'; 100];
    let mate = PackedRead2Bit::from_ascii(&s[a + 120..a + 220], &q).revcomp();
    left_lens
        .iter()
        .map(|&l| {
            let r1 = [&s[d - l..d], &s[a..a + 100 - l]].concat();
            (PackedRead2Bit::from_ascii(&r1, &q), mate)
        })
        .collect()
}

fn split_count(
    pairs: &[Pair],
    idx: &VariantSplicedIndex,
    (d, a): (usize, usize),
) -> Option<(u32, SpliceStrand)> {
    let rows = align_paired_batch(idx, pairs, &AlignConfig::default()).jaccard_rows;
    rows.iter()
        .find(|r| (r.key.donor_pos() as usize, r.key.acceptor_pos() as usize) == (d, a))
        .map(|r| (r.split_count, r.key.strand()))
}

#[test]
fn snv_created_gt_donor_is_split_aligned_and_reported_without_vcf() {
    let s = reference();
    let idx = index(&s, &[]);
    let anchors = [12usize, 16, 25, 40, 50, 60, 75, 84, 88];
    let pairs = split_pairs(&s, GAIN, &anchors);
    for (l, (r1, r2)) in anchors.iter().zip(&pairs) {
        let m = align_pair_mates(&idx, r1, r2, &AlignConfig::default())
            .0
            .unwrap();
        let j = m.junctions_slice();
        let got = j
            .first()
            .map(|x| (x.donor_pos as usize, x.acceptor_pos as usize, x.strand));
        assert_eq!(
            (j.len(), got),
            (1, Some((GAIN.0, GAIN.1, SpliceStrand::NonCanonical))),
            "left anchor {l}"
        );
    }
    assert_eq!(
        split_count(&pairs, &idx, GAIN),
        Some((9, SpliceStrand::NonCanonical))
    );
    // With the carrier VCF the same junction is canonical GT-AG on the ALT haplotype.
    let vcf = [IndexSnp {
        chrom_id: 0,
        pos_0b: 4_000, // GAIN.0
        alt_base: b'G',
    }];
    assert_eq!(
        split_count(&pairs, &index(&s, &vcf), GAIN),
        Some((9, SpliceStrand::Forward))
    );
}

#[test]
fn weak_or_fully_noncanonical_novel_junctions_are_not_reported() {
    let s = reference();
    let idx = index(&s, &[]);
    let mut pairs = split_pairs(&s, WEAK, &[30, 60]);
    pairs.extend(split_pairs(&s, NONE, &[20, 30, 40, 50, 60, 70, 80]));
    assert_eq!(split_count(&pairs, &idx, WEAK), None);
    assert_eq!(split_count(&pairs, &idx, NONE), None);
    // A third read lifts the half-canonical junction over the >= 3 unique-read floor.
    pairs.extend(split_pairs(&s, WEAK, &[45]));
    assert_eq!(
        split_count(&pairs, &idx, WEAK),
        Some((3, SpliceStrand::NonCanonical))
    );
}
