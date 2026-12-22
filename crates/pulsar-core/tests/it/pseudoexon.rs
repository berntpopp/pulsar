//! Short deep-intronic pseudoexon: reads spanning the whole exon (exon-PE-exon, two junctions).

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const EXON_A: (u32, u32) = (2_000, 2_400);
const EXON_C: (u32, u32) = (9_000, 9_400);
const PE: (u32, u32) = (5_000, 5_085);

fn reference(donor: [u8; 2]) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5053_4555_444F);
    let mut s: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // Unambiguous breakpoints: exon edges `CCCC`, intron edges `GTAA..TTAG` (no tie extension).
    for (d, a) in [(EXON_A.1, PE.0), (PE.1, EXON_C.0)] {
        let (d, a) = (d as usize, a as usize);
        s[d - 4..d].copy_from_slice(b"CCCC");
        s[d..d + 4].copy_from_slice(b"GTAA");
        s[a - 4..a].copy_from_slice(b"TTAG");
        s[a..a + 4].copy_from_slice(b"CCCC");
    }
    s[PE.1 as usize..PE.1 as usize + 2].copy_from_slice(&donor);
    s
}

fn index(seq: &[u8]) -> VariantSplicedIndex {
    let ctg = IndexContig {
        name: "c1".into(),
        seq: seq.to_vec(),
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![EXON_A, EXON_C],
    };
    VariantSplicedIndex::build(&[ctg], &[], &[tx])
}

type Summary = (Vec<(u32, u32, SpliceStrand)>, (u16, u16), Vec<i8>);

/// `exon A (left bp) + pseudoexon (+ optional 4-bp insertion) + exon C`, 150 bp.
fn align_whole_pe(idx: &VariantSplicedIndex, s: &[u8], left: usize, ins: bool) -> Option<Summary> {
    let (a_end, c_start) = (EXON_A.1 as usize, EXON_C.0 as usize);
    let mut pe = s[PE.0 as usize..PE.1 as usize].to_vec();
    if ins {
        pe.splice(30..30, *b"AAAC");
    }
    let right = 150 - left - pe.len();
    let seq1 = [
        &s[a_end - left..a_end],
        &pe[..],
        &s[c_start..c_start + right],
    ]
    .concat();
    let q = [b'I'; 150];
    let r1 = PackedRead2Bit::from_ascii(&seq1, &q);
    let r2 = PackedRead2Bit::from_ascii(&s[c_start + 150..c_start + 300], &q).revcomp();
    let m = align_pair_mates(idx, &r1, &r2, &AlignConfig::default()).0?;
    let (indels, n) = m.indels_u16();
    let juncs = m.junctions_slice().iter();
    Some((
        juncs
            .map(|j| (j.donor_pos, j.acceptor_pos, j.strand))
            .collect(),
        (m.r_start, m.r_end),
        indels[..n].iter().map(|&(_, d)| d).collect(),
    ))
}

#[test]
fn whole_pseudoexon_reads_are_split_twice() {
    for (donor, st2) in [
        (*b"GT", SpliceStrand::Forward),
        (*b"AT", SpliceStrand::NonCanonical),
    ] {
        let s = reference(donor);
        let idx = index(&s);
        let want = vec![
            (EXON_A.1, PE.0, SpliceStrand::Forward),
            (PE.1, EXON_C.0, st2),
        ];
        for ins in [false, true] {
            let ind = if ins { vec![-4] } else { vec![] };
            for left in [12usize, 20, 30, 40, 44] {
                let got = align_whole_pe(&idx, &s, left, ins).unwrap();
                assert_eq!(
                    got,
                    (want.clone(), (0, 150), ind.clone()),
                    "ins={ins} left={left}"
                );
            }
        }
    }
}

/// REF `CT` donor (variant-created `GT` in the reads) and exon C starting with `C`: the copy
/// shifted by one (`TC-GC`, also half-canonical, one bp longer anchor) must not win.
#[test]
fn variant_created_donor_is_not_repeat_shifted() {
    let s = reference(*b"CT");
    let idx = index(&s);
    let (pe_end, c_start) = (PE.1 as usize, EXON_C.0 as usize);
    let q = [b'I'; 150];
    for left in [20usize, 38, 53, 74] {
        let seq1 = [&s[pe_end - left..pe_end], &s[c_start..c_start + 150 - left]].concat();
        let r1 = PackedRead2Bit::from_ascii(&seq1, &q);
        let r2 = PackedRead2Bit::from_ascii(&s[c_start + 200..c_start + 350], &q).revcomp();
        let m = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default())
            .0
            .unwrap();
        let got: Vec<_> = m
            .junctions_slice()
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(got, vec![(PE.1, EXON_C.0)], "left={left}");
    }
}
