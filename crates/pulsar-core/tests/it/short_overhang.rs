//! A learned (sample-novel) junction takes a 3-4 bp overhang (below the 5-bp anchor floor) only
//! when the overhang is exact and the unspliced read would mismatch there.
//! Annotated junctions already take any overhang through the spliced transcript windows.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const EXON_A: (u32, u32) = (2_000, 2_400);
const EXON_C: (u32, u32) = (9_000, 9_400);
const PE: (u32, u32) = (5_000, 5_085); // unannotated pseudoexon; A -> PE and PE -> C are learned

/// Random reference: exon `CCCC|<intron5>..TTAG|TGCA` pseudoexon `ACTC|GTAA..TTAG|CCCC` exon
/// (pseudoexon edges differ from exon C's, so a short overhang has one exon to match).
fn reference(intron5: [u8; 4]) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x0BE3_4A26);
    let mut s: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for (d, a, i5) in [(EXON_A.1, PE.0, intron5), (PE.1, EXON_C.0, *b"GTAA")] {
        let (d, a) = (d as usize, a as usize);
        s[d - 4..d].copy_from_slice(b"CCCC");
        s[d..d + 4].copy_from_slice(&i5);
        s[a - 4..a].copy_from_slice(b"TTAG");
        s[a..a + 4].copy_from_slice(b"CCCC");
    }
    s[PE.0 as usize..PE.0 as usize + 4].copy_from_slice(b"TGCA");
    s[PE.1 as usize - 4..PE.1 as usize].copy_from_slice(b"ACTC");
    s
}

fn index(s: &[u8]) -> VariantSplicedIndex {
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.to_vec(),
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![EXON_A, EXON_C],
    };
    let mut idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let fwd = SpliceStrand::Forward;
    idx.chroms[0].learned_donors = vec![(EXON_A.1, PE.0, fwd), (PE.1, EXON_C.0, fwd)];
    idx.chroms[0].learned_acceptors = vec![(PE.0, EXON_A.1, fwd), (EXON_C.0, PE.1, fwd)];
    idx
}

type Got = Option<(Vec<(u32, u32)>, (u16, u16))>;

/// 150-bp read across learned junction `(d, a)` with `left` bp before `d`.
fn align(idx: &VariantSplicedIndex, s: &[u8], (d, a): (u32, u32), left: usize) -> Got {
    let (d, a) = (d as usize, a as usize);
    let seq = [&s[d - left..d], &s[a..a + 150 - left]].concat();
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 150]);
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let m = align_pair_mates(idx, &r1, &empty, &AlignConfig::default()).0?;
    let js = m
        .junctions_slice()
        .iter()
        .map(|j| (j.donor_pos, j.acceptor_pos));
    Some((js.collect(), (m.r_start, m.r_end)))
}

#[test]
fn three_and_four_bp_overhangs_use_a_learned_junction() {
    let s = reference(*b"GTAA");
    let idx = index(&s);
    // right overhang into the pseudoexon, left overhang from it
    for (j, lefts) in [((EXON_A.1, PE.0), [147, 146]), ((PE.1, EXON_C.0), [3, 4])] {
        for left in lefts {
            assert_eq!(
                align(&idx, &s, j, left),
                Some((vec![j], (0, 150))),
                "{left}"
            );
        }
    }
    let two = align(&idx, &s, (EXON_A.1, PE.0), 148);
    assert!(two.as_ref().is_some_and(|(js, _)| js.is_empty()), "{two:?}");
}

#[test]
fn an_intronic_tail_matching_the_pseudoexon_by_chance_stays_unspliced() {
    // The intron after exon A starts `TGCA`, like the pseudoexon: a 3-bp tail matches both.
    let s = reference(*b"TGCA");
    let idx = index(&s);
    let got = align(&idx, &s, (EXON_A.1, PE.0), 147);
    assert!(
        got.as_ref()
            .is_some_and(|(js, r)| js.is_empty() && *r == (0, 150)),
        "{got:?}"
    );
}

/// #353: a learned junction reached as the second junction of a chained overhang pays its learned
/// cost: a non-canonical one needs an exact overhang, as when it is reached directly.
#[test]
fn chained_learned_second_junction_enforces_learned_cost() {
    let (b, d_exon, c_acc) = ((5_000u32, 5_030u32), (7_000u32, 7_400u32), 9_000u32);
    let mut s = reference(*b"GTAA");
    for (don, acc) in [(EXON_A.1, b.0), (b.1, d_exon.0)] {
        let (don, acc) = (don as usize, acc as usize);
        s[don..don + 4].copy_from_slice(b"GTAA");
        s[acc - 4..acc].copy_from_slice(b"TTAG");
    }
    s[c_acc as usize - 2..c_acc as usize].copy_from_slice(b"CC");
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![EXON_A, b, d_exon],
    };
    let mut idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let nc = SpliceStrand::NonCanonical;
    idx.chroms[0].learned_donors = vec![(b.1, c_acc, nc)];
    idx.chroms[0].learned_acceptors = vec![(c_acc, b.1, nc)];
    let (a1, b0, b1, c) = (
        EXON_A.1 as usize,
        b.0 as usize,
        b.1 as usize,
        c_acc as usize,
    );
    let mut seq = [&s[a1 - 60..a1], &s[b0..b1], &s[c..c + 10]].concat();
    seq[95] = if seq[95] == b'A' { b'C' } else { b'A' }; // 1 mismatch in the 10-bp learned NC tail
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 100]);
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let m = align_pair_mates(&idx, &r1, &empty, &AlignConfig::default()).0;
    let js: Vec<_> = m
        .iter()
        .flat_map(|m| {
            m.junctions_slice()
                .iter()
                .map(|j| (j.donor_pos, j.acceptor_pos))
        })
        .collect();
    assert!(!js.contains(&(b.1, c_acc)), "{js:?}");
}
