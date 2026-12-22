//! Short reads across novel junctions built from annotated or nearby splice sites (H11 misses):
//! a small alternative 5'/3' splice-site shift must not become "annotated junction + indel", and
//! an exon skip / read-through joining an annotated donor to a far annotated acceptor (> 16 kb) must
//! be found from a short overhang.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, MateAlignment, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const EXON_A: (u32, u32) = (2_000, 2_400);
const EXON_B: (u32, u32) = (30_000, 30_100);
const EXON_C: (u32, u32) = (65_000, 65_400);

/// Random reference with unambiguous `CCCC|GTAAGT..TTAG|CCCC` edges at every annotated site; the
/// intron starts `GTAAGT` and ends `AGTTAG`, so a donor 4 bp in (`GT` at +4) and an acceptor 4 bp
/// before the annotated one (`AG` at -4) are canonical alternative sites.
fn reference() -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4E4F_5645_4C53);
    let mut s: Vec<u8> = (0..70_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for (d, a) in [(EXON_A.1, EXON_B.0), (EXON_B.1, EXON_C.0)] {
        let (d, a) = (d as usize, a as usize);
        s[d - 4..d].copy_from_slice(b"CCCC");
        s[d..d + 8].copy_from_slice(b"GTAAGTAC");
        s[a - 8..a].copy_from_slice(b"CTAGTTAG");
        s[a..a + 4].copy_from_slice(b"CCCC");
    }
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
        exons: vec![EXON_A, EXON_B, EXON_C],
    };
    VariantSplicedIndex::build(&[ctg], &[], &[tx])
}

/// Single-end 100 bp read `s[d - left..d] + s[a..a + 100 - left]`.
fn align_split(
    idx: &VariantSplicedIndex,
    s: &[u8],
    junc: (u32, u32),
    left: usize,
) -> Option<MateAlignment> {
    let (d, a) = (junc.0 as usize, junc.1 as usize);
    let seq = [&s[d - left..d], &s[a..a + 100 - left]].concat();
    let q = [b'I'; 100];
    let r1 = PackedRead2Bit::from_ascii(&seq, &q);
    let r2 = PackedRead2Bit::from_ascii(&[], &[]);
    align_pair_mates(idx, &r1, &r2, &AlignConfig::default()).0
}

/// The same read sequenced from the other strand (stranded single-end protocols).
fn align_split_rc(
    idx: &VariantSplicedIndex,
    s: &[u8],
    junc: (u32, u32),
    left: usize,
) -> Option<MateAlignment> {
    let (d, a) = (junc.0 as usize, junc.1 as usize);
    let seq = [&s[d - left..d], &s[a..a + 100 - left]].concat();
    let q = [b'I'; 100];
    let r1 = PackedRead2Bit::from_ascii(&seq, &q).revcomp();
    let r2 = PackedRead2Bit::from_ascii(&[], &[]);
    align_pair_mates(idx, &r1, &r2, &AlignConfig::default()).0
}

/// `(junctions, inline indel count, aligned read range)`.
fn summary(m: &MateAlignment) -> (Vec<(u32, u32)>, usize, (u16, u16)) {
    let juncs = m
        .junctions_slice()
        .iter()
        .map(|j| (j.donor_pos, j.acceptor_pos))
        .collect();
    (juncs, m.indels_u16().1, (m.r_start, m.r_end))
}

#[test]
fn small_alt_site_shift_is_a_novel_junction_not_an_indel() {
    let s = reference();
    let idx = index(&s);
    let (d, a) = (EXON_A.1, EXON_B.0);
    // Shifted sites (H11 A5SS +4 bp, pe100u A3SS) plus the annotated junction itself.
    for (name, junc) in [
        ("a5ss+4", (d + 4, a)),
        ("a3ss-4", (d, a - 4)),
        ("annotated", (d, a)),
    ] {
        for left in [30usize, 50, 64, 70] {
            let got = summary(&align_split(&idx, &s, junc, left).unwrap());
            assert_eq!(got, (vec![junc], 0, (0, 100)), "{name} left={left}");
            let rc = align_split_rc(&idx, &s, junc, left).unwrap();
            assert_eq!(
                summary(&rc).0,
                vec![junc],
                "{name} reverse strand left={left}"
            );
            assert_eq!(summary(&rc).1, 0, "{name} reverse strand left={left}");
        }
    }
}

#[test]
fn far_annotated_site_pair_rescues_short_overhang_skip() {
    let plain = reference();
    // Microhomology (H11 ST7 83M|17M -> 87M6I7M): exon C starts like intron A (`GTAA`) and exon A
    // ends like intron C (`TTAG`), so each exon core extends 4 bp past its annotated site.
    let mut micro = plain.clone();
    micro[EXON_C.0 as usize..EXON_C.0 as usize + 4].copy_from_slice(b"GTAA");
    micro[EXON_A.1 as usize - 4..EXON_A.1 as usize].copy_from_slice(b"TTAG");
    let skip = (EXON_A.1, EXON_C.0); // 62.6 kb: beyond the 16 kb de novo scan
    for (name, s) in [("plain", plain), ("microhomology", micro)] {
        let idx = index(&s);
        for left in [14usize, 17, 20, 80, 83, 86] {
            let got = summary(&align_split(&idx, &s, skip, left).unwrap());
            assert_eq!(got, (vec![skip], 0, (0, 100)), "{name} skip left={left}");
        }
    }
}

/// H13b RPS19 A3SS +10 (`33M485N1M10D41M`): an acceptor 10 bp into the annotated exon, whose
/// first base happens to match the annotated exon start, is a novel junction, not "annotated
/// junction + 1M + 10-bp deletion".
#[test]
fn long_inward_acceptor_shift_is_a_novel_junction_not_a_deletion() {
    let mut s = reference();
    let (d, a) = (EXON_A.1, EXON_B.0);
    let au = a as usize;
    s[au + 8..au + 11].copy_from_slice(b"AGC"); // canonical acceptor at +10, starting like exon B
    let idx = index(&s);
    for left in [30usize, 40, 50, 64] {
        let got = summary(&align_split(&idx, &s, (d, a + 10), left).unwrap());
        assert_eq!(got, (vec![(d, a + 10)], 0, (0, 100)), "left={left}");
    }
}

/// A5SS mirror (#352): a canonical donor 8 or 10 bp inside the annotated exon is a novel junction,
/// not "kD + annotated junction" (the deletion lies in the pre-junction span).
#[test]
fn long_inward_donor_shift_is_a_novel_junction_not_a_deletion() {
    for k in [8u32, 10] {
        let junc = (EXON_A.1 - k, EXON_B.0);
        let mut s = reference();
        let dk = junc.0 as usize;
        s[dk..dk + 2].copy_from_slice(b"GT"); // canonical donor k bp inside exon A
        let idx = index(&s);
        for left in [30usize, 50, 64] {
            let got = summary(&align_split(&idx, &s, junc, left).unwrap());
            assert_eq!(got, (vec![junc], 0, (0, 100)), "k={k} left={left}");
        }
    }
}

/// A germline deletion ending at the donor reads exactly like an inward donor shift onto a `GT`
/// (HG002 chr16:1067030 13-bp deletion; pricing it as a junction added 337 recurrent false
/// junctions to H7b). Without a VCF the aligner keeps "deletion + annotated junction".
#[test]
fn deletion_ending_at_donor_stays_a_deletion() {
    let mut s = reference();
    let (don, acc) = (EXON_A.1 as usize, EXON_B.0 as usize);
    s[don - 4..don - 2].copy_from_slice(b"GT"); // a canonical donor 4 bp inside exon A
    let idx = index(&s);
    for left in [30usize, 50, 64] {
        let seq = [&s[don - 4 - left..don - 4], &s[acc..acc + 100 - left]].concat();
        let q = [b'I'; 100];
        let r1 = PackedRead2Bit::from_ascii(&seq, &q);
        let r2 = PackedRead2Bit::from_ascii(&[], &[]);
        let m = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default())
            .0
            .unwrap();
        assert_eq!(
            summary(&m),
            (vec![(EXON_A.1, EXON_B.0)], 1, (0, 100)),
            "left={left}"
        );
    }
}

/// A germline insertion that adds one copy of a tandem repeat running across the donor (HG002
/// `chr2:189486890 C>CTTTCT` in `(TTTTC)n`) reads like a donor shift onto the next `GT`, but the
/// exon already ends in that unit: it stays "annotated junction + insertion" (the site shift
/// signature is evidence only when the exon is not k-periodic there).
#[test]
fn tandem_repeat_insertion_at_donor_stays_an_insertion() {
    let mut s = reference();
    let (don, acc) = (EXON_A.1 as usize, EXON_B.0 as usize);
    s[don - 5..don + 12].copy_from_slice(b"GTAAGGTAAGGTAAGTA"); // exon ..GTAAG | GTAAG GTAAG TA..
    let idx = index(&s);
    for left in [30usize, 50, 64] {
        let seq = [&s[don - left..don], b"GTAAG", &s[acc..acc + 95 - left]].concat();
        let q = [b'I'; 100];
        for r1 in [
            PackedRead2Bit::from_ascii(&seq, &q),
            PackedRead2Bit::from_ascii(&seq, &q).revcomp(),
        ] {
            let r2 = PackedRead2Bit::from_ascii(&[], &[]);
            let m = align_pair_mates(&idx, &r1, &r2, &AlignConfig::default())
                .0
                .unwrap();
            let (juncs, n_indels, _) = summary(&m);
            assert_eq!(
                (juncs, n_indels),
                (vec![(EXON_A.1, EXON_B.0)], 1),
                "left={left}"
            );
        }
    }
}

/// Segmental duplication: when part of the read's exon core is a > 32-copy repeat, its seeds are
/// dropped and the source copy may be missing from the candidates, so a far annotated-site pairing
/// must not turn the read into a confident novel junction (H7b NBPF `chr1:145293376-145295566`).
#[test]
fn far_site_pairing_is_off_when_seeds_hit_a_high_copy_repeat() {
    let mut s = reference();
    let d = EXON_A.1 as usize;
    let unit = s[d - 70..d - 30].to_vec();
    for c in 0..40 {
        let at = 5_000 + c * 300;
        s[at..at + unit.len()].copy_from_slice(&unit);
    }
    let idx = index(&s);
    let skip = (EXON_A.1, EXON_C.0);
    for left in [80usize, 83] {
        let got = align_split(&idx, &s, skip, left).map(|m| summary(&m).0);
        assert_ne!(got, Some(vec![skip]), "left={left}");
    }
}

/// #353: a repeat-capped read whose short overhang is left clipped must not get far annotated-site
/// pairing back through the post-alignment `far_rescue` re-verification.
#[test]
fn far_rescue_keeps_site_pairing_off_for_repeat_capped_reads() {
    let skip = (EXON_A.1, EXON_C.0);
    let a = skip.1 as usize;
    for repeat in [false, true] {
        let mut s = reference();
        let eb = EXON_B.1 as usize; // exon B must not end like exon A, or the read takes B-C
        s[eb - 16..eb].copy_from_slice(b"TTGTTGTTGTTGTTGT");
        if repeat {
            let unit = s[a + 30..a + 70].to_vec(); // exon C core copied 40x: its seeds are dropped
            for c in 0..40 {
                let at = 5_000 + c * 300;
                s[at..at + unit.len()].copy_from_slice(&unit);
            }
        }
        let idx = index(&s);
        for left in [14usize, 15] {
            let got = align_split(&idx, &s, skip, left).map(|m| summary(&m).0);
            if repeat {
                assert_ne!(
                    got,
                    Some(vec![skip]),
                    "repeat-capped read paired, left={left}"
                );
            } else {
                assert_eq!(got, Some(vec![skip]), "control left={left}");
            }
        }
    }
}

/// H7c `CASE_07` A5SS (`chr20:41363861-41365030`, #361): the 4 extra exon bases end like the exon
/// before the junction, so the "annotated junction + 4I" alignment left-shifts the insertion one
/// base into the pre-junction span (`142M4I1M1173N3M`). It must still be priced as a site shift, so
/// a 7-bp tail (`left = 93`) takes the sample-learned shifted junction.
#[test]
fn left_shifted_insertion_before_junction_is_a_site_shift() {
    let mut s = reference();
    let (d, a) = (EXON_A.1, EXON_B.0);
    s[d as usize - 1] = b'G'; // exon A ends like the shifted bases `TTAG`
    let mut idx = index(&s);
    let junc = (d, a - 4);
    idx.chroms[0].learned_donors = vec![(junc.0, junc.1, SpliceStrand::Forward)];
    idx.chroms[0].learned_acceptors = vec![(junc.1, junc.0, SpliceStrand::Forward)];
    for left in [30usize, 64, 90, 93, 96] {
        let got = summary(&align_split(&idx, &s, junc, left).unwrap());
        assert_eq!(got, (vec![junc], 0, (0, 100)), "left={left}");
        let rc = summary(&align_split_rc(&idx, &s, junc, left).unwrap());
        assert_eq!((rc.0, rc.1), (vec![junc], 0), "reverse strand left={left}");
    }
}
