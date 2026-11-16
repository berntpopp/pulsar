//! Short reads across novel junctions with no annotation at all (H13b hidden-junction test): the
//! split must be found from the read and the genome alone, at intron lengths STAR reaches.

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, MateAlignment, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// A 30 kb canonical intron: beyond the 16 kb near scan.
const JUNC: (u32, u32) = (20_000, 50_000);

/// Random 80 kb reference with a `GTAAGT..TTTCAG` intron at `[donor, acceptor)`.
fn reference(donor: usize, acceptor: usize) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x0044_454E_4F56_4F00);
    let mut s: Vec<u8> = (0..80_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    s[donor..donor + 6].copy_from_slice(b"GTAAGT");
    s[acceptor - 6..acceptor].copy_from_slice(b"TTTCAG");
    s
}

fn unannotated_index(s: &[u8]) -> VariantSplicedIndex {
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.to_vec(),
    };
    VariantSplicedIndex::build(&[ctg], &[], &[])
}

/// Single-end 76 bp read `s[d - left..d] + s[a..a + 76 - left]`, forward and reverse complement.
fn align_split(
    idx: &VariantSplicedIndex,
    s: &[u8],
    (d, a): (usize, usize),
    left: usize,
) -> [Option<MateAlignment>; 2] {
    let seq = [&s[d - left..d], &s[a..a + 76 - left]].concat();
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let cfg = AlignConfig::default();
    [r1, r1.revcomp()].map(|r| align_pair_mates(idx, &r, &none, &cfg).0)
}

fn junctions(m: Option<&MateAlignment>) -> Vec<(u32, u32)> {
    m.map(|m| {
        m.junctions_slice()
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect()
    })
    .unwrap_or_default()
}

/// 30 kb canonical intron, beyond the 16 kb near scan: a 16-60 bp overhang on either side is found.
#[test]
fn long_unannotated_intron_split_read() {
    let junc = (JUNC.0 as usize, JUNC.1 as usize);
    let s = reference(junc.0, junc.1);
    let idx = unannotated_index(&s);
    let want = vec![JUNC];
    for left in [16usize, 20, 30, 38, 46, 56, 60] {
        for (strand, m) in align_split(&idx, &s, junc, left).iter().enumerate() {
            assert_eq!(
                junctions(m.as_ref()),
                want,
                "left={left} strand={strand} {m:?}"
            );
        }
    }
}

/// A short overhang onto a far intron is ambiguous (a 12-mer hits ~once per 16 Mb by chance): an
/// 11 bp overhang beyond 16 kb is soft-clipped, never forced onto a junction.
#[test]
fn short_far_overhang_is_not_a_junction() {
    let junc = (JUNC.0 as usize, JUNC.1 as usize);
    let s = reference(junc.0, junc.1);
    let idx = unannotated_index(&s);
    for left in [11usize, 65] {
        for (strand, m) in align_split(&idx, &s, junc, left).iter().enumerate() {
            assert!(
                junctions(m.as_ref()).is_empty(),
                "left={left} strand={strand}"
            );
        }
    }
}

/// H13b `65M47648N5M5S`: a 10 bp overhang onto a novel acceptor 500 bp downstream whose first 5
/// bases also start a far annotated exon. The partial annotated hit (5 bp + 5 bp clip) must not
/// stop the de novo search that explains the whole overhang.
#[test]
fn partial_annotated_hit_does_not_hide_novel_junction() {
    let (d, a_near, a_far) = (20_000usize, 20_500usize, 60_000usize);
    let mut s = reference(d, a_far);
    s[a_near - 2..a_near].copy_from_slice(b"AG");
    let (head, tail) = s.split_at_mut(a_far);
    tail[..5].copy_from_slice(&head[a_near..a_near + 5]);
    tail[5] = if head[a_near + 5] == b'A' { b'C' } else { b'A' };
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let to_u32 = |x: usize| u32::try_from(x).unwrap_or(u32::MAX);
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![
            (to_u32(d - 300), to_u32(d)),
            (to_u32(a_far), to_u32(a_far + 300)),
        ],
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let want = vec![(to_u32(d), to_u32(a_near))];
    for (strand, m) in align_split(&idx, &s, (d, a_near), 66).iter().enumerate() {
        assert_eq!(junctions(m.as_ref()), want, "strand={strand}");
    }
}

/// H13b far-scan false junctions: an unspliced read whose 3' end carries 4 sequencing errors (the
/// core stops there), with an exact copy of that erroneous end (a repeat) next to an `AG` 40 kb
/// downstream and a `GT` where the core stops. The end still matches its own locus far better than
/// intron sequence would, so it stays mismatches (or a clip), never a 40 kb junction.
#[test]
fn error_tail_is_not_a_far_junction() {
    let (start, b, copy) = (10_000usize, 10_056usize, 50_000usize);
    let mut s = reference(30_000, 31_000);
    s[b..b + 2].copy_from_slice(b"GT");
    let mut seq = s[start..start + 76].to_vec();
    for c in &mut seq[56..60] {
        *c = if *c == b'A' { b'C' } else { b'A' };
    }
    s[copy - 2..copy].copy_from_slice(b"AG");
    s[copy..copy + 20].copy_from_slice(&seq[56..76]);
    let idx = unannotated_index(&s);
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
    for (strand, r) in [r1, r1.revcomp()].iter().enumerate() {
        let m = align_pair_mates(&idx, r, &none, &AlignConfig::default()).0;
        assert!(junctions(m.as_ref()).is_empty(), "strand={strand}");
    }
}

/// H13b `20M107099N55M` for a `19M1D56M` read: the 20 bp before a 1-bp deletion also occur 50 kb
/// upstream next to a `GT`, and the deleted base leaves an `AG`. The local deletion explains the
/// read; the far junction must not pre-empt it.
#[test]
fn local_deletion_is_not_a_far_junction() {
    let (l, x) = (60_000usize, 10_000usize);
    let mut s = reference(30_000, 31_000);
    s[l + 19..l + 21].copy_from_slice(b"AG");
    let (head, tail) = s.split_at_mut(l);
    head[x..x + 20].copy_from_slice(&tail[..20]);
    head[x + 20..x + 22].copy_from_slice(b"GT");
    let seq = [&s[l..l + 20], &s[l + 21..l + 77]].concat();
    let idx = unannotated_index(&s);
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
    for (strand, r) in [r1, r1.revcomp()].iter().enumerate() {
        let m = align_pair_mates(&idx, r, &none, &AlignConfig::default()).0;
        assert!(junctions(m.as_ref()).is_empty(), "strand={strand}");
    }
}

/// H13b `45M30S`: a Q2 base at the start of an overhang too short to hold a seed (20 bp, 2 kb
/// intron) must not stop the near scan; its k-mer moves past the low-quality base.
#[test]
fn low_quality_overhang_start_still_splits() {
    let junc = (20_000usize, 22_000usize);
    let s = reference(junc.0, junc.1);
    let idx = unannotated_index(&s);
    let seq = [&s[junc.0 - 56..junc.0], &s[junc.1..junc.1 + 20]].concat();
    let mut qual = [b'I'; 76];
    qual[56] = b'#';
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let r1 = PackedRead2Bit::from_ascii(&seq, &qual);
    let want = vec![(20_000u32, 22_000u32)];
    for (strand, r) in [r1, r1.revcomp()].iter().enumerate() {
        let m = align_pair_mates(&idx, r, &none, &AlignConfig::default()).0;
        assert_eq!(junctions(m.as_ref()), want, "strand={strand}");
    }
}

/// #354: the near (`<= 16_384` bp) and far (`> 16_384` bp) overhang scans meet without a gap, and
/// the far scan reaches `max_intron_len` from either side.
#[test]
fn near_and_far_overhang_scans_leave_no_intron_length_gap() {
    let d = JUNC.0 as usize;
    let cfg = AlignConfig {
        max_intron_len: 30_000,
        ..AlignConfig::default()
    };
    for intron in [
        16_374u32, 16_375, 16_380, 16_384, 16_385, 16_392, 16_393, 29_990, 30_000,
    ] {
        let want = vec![(JUNC.0, JUNC.0 + intron)];
        let a = want[0].1 as usize;
        let s = reference(d, a);
        let idx = unannotated_index(&s);
        for left in [16usize, 60] {
            let seq = [&s[d - left..d], &s[a..a + 76 - left]].concat();
            let r1 = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
            let none = PackedRead2Bit::from_ascii(&[], &[]);
            let m = align_pair_mates(&idx, &r1, &none, &cfg).0;
            assert_eq!(junctions(m.as_ref()), want, "intron={intron} left={left}");
        }
    }
}

/// Both v0.21 overhang approximations off: the v0.20 per-breakpoint, mate-blind scans.
fn v020_scans() -> AlignConfig {
    AlignConfig {
        overhang_mate_bound: false,
        overhang_single_scan: false,
        ..AlignConfig::default()
    }
}

/// Option A (`overhang_mate_bound`, default on): R2's right overhang (R2 forward, R1 reverse) may splice only
/// up to R1's end + 1 kb. With R1 downstream of the acceptor the junction is found either way; with
/// R1 inside the intron, > 1 kb before the acceptor, only the unbounded scan reaches it.
#[test]
fn mate_bound_clamps_the_mate_facing_near_overhang() {
    let (d, a) = (20_000u32, 30_000u32);
    let s = reference(d as usize, a as usize);
    let (d, a, want) = (d as usize, a as usize, vec![(d, a)]);
    let idx = unannotated_index(&s);
    let r2_seq = [&s[d - 56..d], &s[a..a + 20]].concat();
    let r2 = PackedRead2Bit::from_ascii(&r2_seq, &[b'I'; 76]);
    let mate_at = |p: usize| PackedRead2Bit::from_ascii(&s[p..p + 76], &[b'I'; 76]).revcomp();
    let (on, v020) = (AlignConfig::default(), v020_scans());
    for (r1_pos, bounded_finds) in [(a + 300, true), (a - 1_100, false)] {
        let r1 = mate_at(r1_pos);
        let off = align_pair_mates(&idx, &r1, &r2, &v020);
        assert_eq!(junctions(off.1.as_ref()), want, "off r1={r1_pos}");
        let got = junctions(align_pair_mates(&idx, &r1, &r2, &on).1.as_ref());
        assert_eq!(got == want, bounded_finds, "on r1={r1_pos} {got:?}");
    }
}

/// Option D (`overhang_single_scan`, default on): one locator scan per near call aligns every 1-67 bp left
/// or right overhang (both strands, 2 kb and 10 kb introns, a 2.5 kb short-overhang window next to
/// 16 kb ones) exactly as one scan per breakpoint does.
#[test]
fn single_scan_near_overhang_matches_per_breakpoint_scans() {
    let (on, v020) = (AlignConfig::default(), v020_scans());
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    for intron in [2_000usize, 10_000] {
        let (d, a) = (20_000usize, 20_000 + intron);
        let s = reference(d, a);
        let idx = unannotated_index(&s);
        for left in 9usize..=67 {
            let seq = [&s[d - left..d], &s[a..a + 76 - left]].concat();
            let r = PackedRead2Bit::from_ascii(&seq, &[b'I'; 76]);
            for r in [r, r.revcomp()] {
                let base = align_pair_mates(&idx, &r, &none, &v020).0;
                let one = align_pair_mates(&idx, &r, &none, &on).0;
                assert_eq!(format!("{one:?}"), format!("{base:?}"), "{intron} {left}");
                if (16..=60).contains(&left) {
                    assert_eq!(junctions(one.as_ref()).len(), 1, "{intron} {left}");
                }
            }
        }
    }
}
