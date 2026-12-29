//! Where the two mates of a fragment go, and how many loci and edits they are given.

#![expect(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "simulation helpers outside #[test] functions"
)]

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexTranscript, MateAlignment, VariantSplicedIndex,
    align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{ShortReadVcfAccumulator, ShortVcfConfig};
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

type Mates = (Option<MateAlignment>, Option<MateAlignment>);

fn random_seq(seed: u64, len: usize) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..len).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
}

/// `seq` with a different base at `n` evenly spread positions.
fn diverged(seq: &[u8], n: usize) -> Vec<u8> {
    let mut out = seq.to_vec();
    for i in 0..n {
        let p = 7 + (i * (seq.len() - 14)).div_euclid(n);
        out[p] = b"CGTA"[b"ACGT".iter().position(|&b| b == out[p]).unwrap()];
    }
    out
}

fn build(seqs: &[&[u8]], snps: &[IndexSnp], txs: &[IndexTranscript]) -> VariantSplicedIndex {
    let ctgs: Vec<IndexContig> = (seqs.iter().enumerate())
        .map(|(i, s)| IndexContig {
            name: format!("c{i}"),
            seq: s.to_vec(),
        })
        .collect();
    VariantSplicedIndex::build(&ctgs, snps, txs)
}

fn pack(s: &[u8]) -> PackedRead2Bit {
    PackedRead2Bit::from_ascii(s, &vec![b'I'; s.len()])
}

/// Align forward `r1` and the reverse complement of `r2`.
fn align(idx: &VariantSplicedIndex, r1: &[u8], r2: &[u8], cfg: &AlignConfig) -> Mates {
    align_pair_mates(idx, &pack(r1), &pack(r2).revcomp(), cfg)
}

fn place(m: Option<MateAlignment>) -> (u8, u32, u8) {
    let m = m.expect("mapped");
    (m.chrom_id, m.start_pos(), m.nm())
}

/// R2 is exact on `c1`; a copy with `nm` mismatches lies 1.5 kb before R1, where a pair can never be
/// proper. The copy must not replace the exact alignment.
#[test]
fn diverged_copy_on_the_wrong_side_of_its_mate_does_not_replace_an_exact_mate() {
    for nm in [2, 4, 6, 8, 10] {
        let (mut a, b) = (random_seq(nm as u64, 20_000), random_seq(99, 20_000));
        a[4_500..4_600].copy_from_slice(&diverged(&b[8_000..8_100], nm));
        let idx = build(&[&a, &b], &[], &[]);
        let r1 = &a[6_000..6_100];
        let (m1, m2) = align(&idx, r1, &b[8_000..8_100], &AlignConfig::default());
        assert_eq!(place(m1), (0, 6_000, 0), "nm {nm}");
        assert_eq!(place(m2), (1, 8_000, 0), "nm {nm}");
    }
}

/// The same copy 200 bp after R1 makes a proper pair: it stays the preferred placement.
#[test]
fn nearby_copy_that_makes_a_proper_pair_is_still_preferred() {
    let (mut a, b) = (random_seq(5, 20_000), random_seq(99, 20_000));
    a[6_200..6_300].copy_from_slice(&diverged(&b[8_000..8_100], 3));
    let idx = build(&[&a, &b], &[], &[]);
    let r1 = &a[6_000..6_100];
    let (m1, m2) = align(&idx, r1, &b[8_000..8_100], &AlignConfig::default());
    assert_eq!((place(m1), place(m2)), ((0, 6_000, 0), (0, 6_200, 3)));
}

/// A copy next to R1 may have up to 4 edits more than the exact placement elsewhere.
#[test]
fn nearby_copy_gives_way_to_an_exact_placement_beyond_four_edits() {
    for (nm, want) in [(4, (0, 6_200, 4)), (5, (1, 8_000, 0)), (8, (1, 8_000, 0))] {
        let (mut a, b) = (random_seq(5, 20_000), random_seq(99, 20_000));
        a[6_200..6_300].copy_from_slice(&diverged(&b[8_000..8_100], nm));
        let idx = build(&[&a, &b], &[], &[]);
        let r1 = &a[6_000..6_100];
        let (m1, m2) = align(&idx, r1, &b[8_000..8_100], &AlignConfig::default());
        assert_eq!((place(m1), place(m2)), ((0, 6_000, 0), want), "nm {nm}");
    }
}

#[test]
fn mates_of_a_fusion_stay_on_their_own_contigs() {
    let (a, b) = (random_seq(5, 20_000), random_seq(99, 20_000));
    let idx = build(&[&a, &b], &[], &[]);
    let (r1, r2) = (diverged(&a[6_000..6_100], 1), diverged(&b[8_000..8_100], 2));
    let (m1, m2) = align(&idx, &r1, &r2, &AlignConfig::default());
    assert!(!m1.unwrap().is_proper_pair(&m2.unwrap()));
    assert_eq!((place(m1), place(m2)), ((0, 6_000, 1), (1, 8_000, 2)));
}

/// `FLAG 0x2` follows the run's `align.max_intron_len`, not a fixed span.
#[test]
fn proper_pair_follows_max_intron_len() {
    let a = random_seq(5, 60_000);
    let idx = build(&[&a], &[], &[]);
    let (r1, r2) = (&a[6_000..6_100], &a[36_000..36_100]);
    for (max_intron_len, want) in [(500_000, true), (10_000, false)] {
        let cfg = AlignConfig {
            max_intron_len,
            ..AlignConfig::default()
        };
        let (m1, m2) = align(&idx, r1, r2, &cfg);
        let (m1, m2) = (m1.unwrap(), m2.unwrap());
        assert_eq!(m1.is_proper_pair(&m2), want, "{max_intron_len}");
    }
}

fn two_exon_gene(last: (u32, u32)) -> IndexTranscript {
    IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(5_000, 5_300), last],
    }
}

/// A read ending 1-3 bp past a junction fits the next exon and the intron. That is one locus, also
/// when a mismatch elsewhere keeps the two placements from being exact.
#[test]
fn read_ending_just_past_a_junction_has_one_locus() {
    let mut a = random_seq(17, 20_000);
    a[5_300..5_304].copy_from_slice(b"GTAC");
    a[7_998..8_003].copy_from_slice(b"AGGTA"); // as the intron start: both placements fit
    let idx = build(&[&a], &[], &[two_exon_gene((8_000, 8_400))]);
    for over in 1..=3 {
        for nm in [0, 1] {
            let exon = &a[5_200 + over..5_300];
            let r1 = [&diverged(exon, nm), &a[8_000..8_000 + over]].concat();
            let m = align(&idx, &r1, &a[8_050..8_150], &AlignConfig::default());
            let m1 = m.0.unwrap();
            assert_eq!(
                (m1.nh, m1.nm(), m1.r_end),
                (1, u8::try_from(nm).unwrap(), 100),
                "{over} {nm}"
            );
        }
    }
}

/// Two copies of a 40-bp stretch behind the same donor are two loci.
#[test]
fn exon_copies_behind_one_donor_stay_two_loci() {
    let mut a = random_seq(17, 20_000);
    a[5_300..5_302].copy_from_slice(b"GT");
    let copy = a[8_000..8_120].to_vec();
    a[9_000..9_120].copy_from_slice(&copy);
    for p in [8_000, 9_000] {
        a[p - 2..p].copy_from_slice(b"AG");
    }
    let txs = [two_exon_gene((8_000, 8_120)), two_exon_gene((9_000, 9_120))];
    let idx = build(&[&a], &[], &txs);
    let r1 = [&a[5_240..5_300], &a[8_000..8_040]].concat();
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let m1 = align_pair_mates(&idx, &pack(&r1), &none, &AlignConfig::default()).0;
    assert_eq!(m1.map(|m| (m.nh, m.nm(), m.junc_cnt)), Some((2, 0, 1)));
}

/// A `1/2` site: either ALT aligns without penalty, `NM` still counts against the reference.
#[test]
fn nm_at_a_triallelic_site_counts_both_alts() {
    let mut a = random_seq(17, 20_000);
    a[5_300..5_302].copy_from_slice(b"GT");
    a[7_998..8_000].copy_from_slice(b"AG");
    let pos = [5_270, 12_050]; // exonic behind a junction, and unspliced
    for p in pos {
        a[p] = b'G';
    }
    let snps: Vec<IndexSnp> = (pos.iter())
        .flat_map(|&p| {
            b"AT".map(|alt_base| IndexSnp {
                chrom_id: 0,
                pos_0b: u32::try_from(p).unwrap(),
                alt_base,
            })
        })
        .collect();
    let idx = build(&[&a], &snps, &[two_exon_gene((8_000, 8_400))]);
    let spliced = [&a[5_240..5_300], &a[8_000..8_040]].concat();
    let plain = a[12_000..12_100].to_vec();
    for (read, at, mate) in [(spliced, 30, 8_050), (plain, 50, 12_150)] {
        for (base, nm, score) in [(b'G', 0, 0), (b'A', 1, 0), (b'T', 1, 0), (b'C', 1, 1)] {
            let mut r1 = read.clone();
            r1[at] = base;
            let m = align(&idx, &r1, &a[mate..mate + 100], &AlignConfig::default());
            let m1 = m.0.unwrap();
            let got = (m1.nm(), m1.edit_distance);
            assert_eq!(got, (nm, score), "{} at {at}", base as char);
        }
    }
}

/// Genomic exons `(3_000, 3_200)`, a `len`-bp middle exon at `a` or at `b`, and `last`, one
/// transcript per middle exon. The last `shared` bases of the two middle exons are the same.
fn exclusive_exons(
    (a, b, len): (usize, usize, usize),
    shared: usize,
    last: usize,
    strand: SpliceStrand,
) -> (Vec<u8>, VariantSplicedIndex) {
    let mut s = random_seq(23, last + 4_000);
    let copy = s[a + len - shared..a + len].to_vec();
    s[b + len - shared..b + len].copy_from_slice(&copy);
    let (d, acc) = match strand {
        SpliceStrand::Reverse => (b"CT", b"AC"),
        _ => (b"GT", b"AG"),
    };
    for p in [3_200, a + len, b + len] {
        s[p..p + 2].copy_from_slice(d);
    }
    for p in [a, b, last] {
        s[p - 2..p].copy_from_slice(acc);
    }
    let ex = |x: usize, n: usize| (u32::try_from(x).unwrap(), u32::try_from(x + n).unwrap());
    let txs = [a, b].map(|m| IndexTranscript {
        chrom_id: 0,
        strand,
        exons: vec![(3_000, 3_200), ex(m, len), ex(last, 400)],
    });
    let idx = build(&[&s], &[], &txs);
    (s, idx)
}

fn blocks(m: &MateAlignment) -> Vec<(u32, u32)> {
    m.spans_slice().iter().map(|s| (s.start, s.end)).collect()
}

/// The first 7 or 12 bp of R2 fit the end of either middle exon. R1 lies in one of them and decides.
/// Exons 2 kb apart are both within reach of R1: the right one is reported, as one of two loci.
#[test]
fn mate_decides_between_two_exons_that_end_alike() {
    let sims = [SpliceStrand::Forward, SpliceStrand::Reverse]
        .into_iter()
        .flat_map(|strand| [(strand, 9_000), (strand, 13_000)]);
    for (strand, b) in sims {
        let (s, idx) = exclusive_exons((7_000, b, 121), 14, 18_000, strand);
        for (at, n) in [(7_000usize, 7usize), (b, 7), (7_000, 12), (b, 12)] {
            let end = at + 121;
            let r1 = &s[at + 5..at + 105];
            let r2 = [&s[end - n..end], &s[18_000..18_100 - n]].concat();
            let (m1, m2) = align(&idx, r1, &r2, &AlignConfig::default());
            let (m1, m2) = (m1.unwrap(), m2.unwrap());
            let v = |x: usize| u32::try_from(x).unwrap();
            let want = [(v(end - n), v(end)), (18_000, v(18_100 - n))];
            assert_eq!(blocks(&m2), want, "{at} or {b}, {n} bp, {strand:?}");
            assert!(m1.is_proper_pair(&m2), "{at} or {b}, {n} bp, {strand:?}");
            let nh = if (at, b) == (7_000, 9_000) { 2 } else { 1 };
            assert_eq!((m1.nh, m2.nh), (1, nh), "{at} or {b}, {n} bp, {strand:?}");
        }
    }
}

/// Two identical exons are two loci for both mates, however short the overhang into them is; a mate
/// next to one of them makes the read unique.
#[test]
fn identical_exons_are_two_loci_unless_the_mate_decides() {
    let (s, idx) = exclusive_exons((7_000, 13_000, 120), 120, 18_000, SpliceStrand::Forward);
    for over in [4, 8, 16, 22, 40] {
        let r1 = [&s[3_100 + over..3_200], &s[7_000..7_000 + over]].concat();
        let r2 = [&s[7_050..7_120], &s[18_000..18_030]].concat();
        let (m1, m2) = align(&idx, &r1, &r2, &AlignConfig::default());
        assert_eq!((m1.unwrap().nh, m2.unwrap().nh), (2, 2), "{over} bp");
        for at in [7_000, 13_000] {
            // R2 in the unspliced intron behind one copy.
            let r2 = &s[at + 200..at + 300];
            let (m1, m2) = align(&idx, &r1, r2, &AlignConfig::default());
            let m1 = m1.unwrap();
            assert_eq!((m1.nh, m2.unwrap().nh), (1, 1), "{over} bp, {at}");
            assert_eq!(m1.end_pos() as usize, at + over, "{over} bp");
        }
    }
}

/// A phased `1|2` site as the VCF reader hands it over: the ALT on H2 has the haplotype bit `0x20`
/// (lower case). Either ALT counts in `NM` and costs nothing.
#[test]
fn nm_at_a_phased_triallelic_site_counts_both_alts() {
    let mut a = random_seq(17, 20_000);
    a[12_050] = b'G';
    for alts in [*b"At", *b"aT", *b"at"] {
        let snps = alts.map(|alt_base| IndexSnp {
            chrom_id: 0,
            pos_0b: 12_050,
            alt_base,
        });
        let idx = build(&[&a], &snps, &[]);
        for (base, nm, score) in [(b'G', 0, 0), (b'A', 1, 0), (b'T', 1, 0), (b'C', 1, 1)] {
            let mut r1 = a[12_000..12_100].to_vec();
            r1[50] = base;
            let m = align(&idx, &r1, &a[12_150..12_250], &AlignConfig::default());
            let m1 = m.0.unwrap();
            let got = (m1.nm(), m1.edit_distance);
            assert_eq!(got, (nm, score), "{alts:?} {}", base as char);
        }
    }
}

/// A copy of R2 with two mismatches near R1 replaces the exact R2 of another contig only if the pair
/// is concordant under the run's `max_intron_len`; the intron in R1 counts towards the span.
#[test]
fn concordant_copy_follows_max_intron_len() {
    let (mut a, b) = (random_seq(31, 30_000), random_seq(99, 20_000));
    a[5_300..5_302].copy_from_slice(b"GT");
    a[15_298..15_300].copy_from_slice(b"AG");
    a[15_600..15_700].copy_from_slice(&diverged(&b[8_000..8_100], 2));
    let idx = build(&[&a, &b], &[], &[two_exon_gene((15_300, 15_400))]);
    let r1 = [&a[5_240..5_300], &a[15_300..15_340]].concat();
    for (max_intron_len, want) in [(500_000, (0, 15_600, 2)), (2_000, (1, 8_000, 0))] {
        let cfg = AlignConfig {
            max_intron_len,
            ..AlignConfig::default()
        };
        let (m1, m2) = align(&idx, &r1, &b[8_000..8_100], &cfg);
        assert_eq!(m1.unwrap().junc_cnt, 1, "{max_intron_len}");
        assert_eq!(place(m2), want, "{max_intron_len}");
    }
}

/// R2 fits two places on another contig and one 1.5 kb before R1, where it cannot make a pair. R1
/// does not decide between them.
#[test]
fn a_copy_on_the_wrong_side_of_its_mate_does_not_settle_a_multimapper() {
    let (mut a, mut b) = (random_seq(5, 20_000), random_seq(99, 20_000));
    let copy = b[8_000..8_100].to_vec();
    b[12_000..12_100].copy_from_slice(&copy);
    a[4_500..4_600].copy_from_slice(&copy);
    let idx = build(&[&a, &b], &[], &[]);
    let (m1, m2) = align(&idx, &a[6_000..6_100], &copy, &AlignConfig::default());
    assert_eq!(place(m1), (0, 6_000, 0));
    assert_eq!(m2.unwrap().nh, 3);
}

/// The mirror image of [`read_ending_just_past_a_junction_has_one_locus`].
#[test]
fn read_starting_just_before_a_junction_has_one_locus() {
    let mut a = random_seq(17, 20_000);
    a[5_297..5_302].copy_from_slice(b"TACGT");
    a[7_997..8_000].copy_from_slice(b"TAG");
    a[5_297..5_300].copy_from_slice(b"TAG"); // as the intron end: both placements fit
    let idx = build(&[&a], &[], &[two_exon_gene((8_000, 8_400))]);
    for over in 1..=3 {
        for nm in [0, 1] {
            let exon = &a[8_000..8_100 - over];
            let r2 = [&a[5_300 - over..5_300], &diverged(exon, nm)].concat();
            let m = align(&idx, &a[5_100..5_200], &r2, &AlignConfig::default());
            let m2 = m.1.unwrap();
            let got = (m2.nh, m2.nm(), m2.r_end);
            assert_eq!(got, (1, u8::try_from(nm).unwrap(), 100), "{over} {nm}");
        }
    }
}

/// Exons joined only pairwise by the annotation: the read is put together from one core and two
/// chained junctions. What the extension of the middle exon counted beyond its end does not stay.
#[test]
fn middle_exon_of_a_chained_junction_is_counted_up_to_its_end() {
    for seed in 0..40 {
        let mut a = random_seq(0x4348 + seed, 12_000);
        let exons = [(5_000u32, 5_300u32), (6_000, 6_014), (8_000, 8_300)];
        let v = |x: u32| x as usize;
        for w in exons.windows(2) {
            a[v(w[0].1)..v(w[0].1) + 2].copy_from_slice(b"GT");
            a[v(w[1].0) - 2..v(w[1].0)].copy_from_slice(b"AG");
        }
        let txs = [0, 1].map(|i| IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![exons[i], exons[i + 1]],
        });
        let idx = build(&[&a], &[], &txs);
        let none = PackedRead2Bit::from_ascii(&[], &[]);
        for left in [20, 30, 56, 66] {
            let r = [
                &a[v(5_300) - left..v(5_300)],
                &a[v(6_000)..v(6_014)],
                &a[v(8_000)..v(8_000) + 86 - left],
            ];
            let m = align_pair_mates(&idx, &pack(&r.concat()), &none, &AlignConfig::default()).0;
            let m = m.unwrap();
            let got = (m.junc_cnt, m.nm(), m.edit_distance, m.soft_clipped);
            assert_eq!(got, (2, 0, 0, 0), "seed {seed}, {left} bp");
        }
    }
}

/// R2 is the unique mate; R1 fits two places 1 kb apart before it, both within a fragment's reach.
/// It is two loci, reported next to its mate, on either side of it.
#[test]
fn of_two_copies_within_reach_the_one_next_to_the_mate_is_reported() {
    let mut a = random_seq(41, 20_000);
    let copy = a[6_000..6_100].to_vec();
    a[7_000..7_100].copy_from_slice(&copy);
    let idx = build(&[&a], &[], &[]);
    for (mate, want) in [(7_200, 7_000), (6_200, 6_000), (5_800, 6_000)] {
        let other = &a[mate..mate + 100];
        let (r1, r2) = if mate > want {
            (&copy[..], other)
        } else {
            (other, &copy[..])
        };
        let (m1, m2) = align(&idx, r1, r2, &AlignConfig::default());
        let (m, o) = if mate > want { (m1, m2) } else { (m2, m1) };
        let (o, m) = (o.unwrap(), m.unwrap());
        // The mate itself has one place, so its bases still count for variants.
        assert_eq!((o.start_pos() as usize, o.nh, o.mapq()), (mate, 1, 60));
        // Behind a mate at 6 200 only the first copy makes a pair.
        let nh = if mate == 6_200 { 1 } else { 2 };
        assert_eq!((m.start_pos() as usize, m.nh), (want, nh), "mate at {mate}");
    }
}

/// Without annotation an exon end that fits two exon copies goes to the nearer one, on both sides: a
/// tandem copy of the gene is no reason for an intron across it.
#[test]
fn of_two_equal_novel_partners_the_shorter_intron_is_taken() {
    let (mut a, none) = (random_seq(43, 40_000), PackedRead2Bit::from_ascii(&[], &[]));
    let exon = a[20_000..20_100].to_vec();
    for p in [14_000, 25_000] {
        a[p..p + 100].copy_from_slice(&exon);
    }
    for (s, e) in [(14_000, 14_100), (20_000, 20_100), (25_000, 25_100)] {
        a[s - 2..s].copy_from_slice(b"AG");
        a[e..e + 2].copy_from_slice(b"GT");
    }
    a[22_998..23_000].copy_from_slice(b"AG"); // the exon at 23 000 follows two of the copies
    a[17_000..17_002].copy_from_slice(b"GT"); // the exon up to 17 000 precedes two
    let idx = build(&[&a], &[], &[]);
    for n in [20, 30, 40] {
        let left = [&exon[100 - n..], &a[23_000..23_100 - n]].concat();
        let right = [&a[16_900 + n..17_000], &exon[..n]].concat();
        for (read, want) in [(left, (20_100, 23_000)), (right, (17_000, 20_000))] {
            let m = align_pair_mates(&idx, &pack(&read), &none, &AlignConfig::default()).0;
            let m = m.unwrap();
            let got = (m.junctions[0].donor_pos, m.junctions[0].acceptor_pos);
            assert_eq!((m.junc_cnt, got), (1, want), "{n} bp: {:?}", blocks(&m));
        }
    }
}

/// Up to 5 bp at a read end that fit two exons by chance say nothing about the locus: the rest of the
/// read and its mate lie in one place. From 6 bp on, and for copies of an exon, there are two loci.
#[test]
fn a_short_end_that_fits_two_exons_is_one_locus() {
    for strand in [SpliceStrand::Forward, SpliceStrand::Reverse] {
        for (n, shared) in (3..=8).flat_map(|n| [(n, n), (n, 40)]) {
            let (s, idx) = exclusive_exons((7_000, 9_000, 121), shared, 12_000, strand);
            let r2 = [&s[7_121 - n..7_121], &s[12_000..12_100 - n]].concat();
            let (m1, m2) = align(&idx, &s[3_050..3_150], &r2, &AlignConfig::default());
            let (m1, m2) = (m1.unwrap(), m2.unwrap());
            let what = format!("{n} of {shared} bp, {strand:?}");
            assert_eq!((m1.junc_cnt, m2.junc_cnt, m2.nm()), (0, 1, 0), "{what}");
            let nh = if n <= 5 && shared == n { 1 } else { 2 };
            assert_eq!((m1.nh, m2.nh), (1, nh), "{what}");
        }
    }
}

/// R2 stays next to R1 with up to 4 edits more than its best place elsewhere. The edits of R1 cost
/// the same in both cases and do not count.
#[test]
fn edits_of_one_mate_do_not_move_the_other_away() {
    let b = random_seq(99, 20_000);
    for (r1_nm, far_nm, near_nm, want) in [
        (0, 0, 4, 0),
        (0, 0, 5, 1),
        (2, 0, 3, 0),
        (4, 0, 1, 0),
        (4, 0, 4, 0),
        (4, 0, 5, 1),
        (3, 1, 5, 0),
        (3, 1, 6, 1),
    ] {
        let mut a = random_seq(31, 20_000);
        let r2 = diverged(&b[8_000..8_100], far_nm);
        a[5_250..5_350].copy_from_slice(&diverged(&r2, near_nm));
        let idx = build(&[&a, &b], &[], &[]);
        let r1 = diverged(&a[5_000..5_100], r1_nm);
        let (m1, m2) = align(&idx, &r1, &r2, &AlignConfig::default());
        let what = format!("{r1_nm} in R1, {far_nm} or {near_nm} in R2");
        assert_eq!(
            place(m1),
            (0, 5_000, u8::try_from(r1_nm).unwrap()),
            "{what}"
        );
        assert_eq!(place(m2).0, want, "{what}");
    }
}

/// R1 lies in one place and carries a homozygous SNV, R2 in a repeat next to it.
#[test]
fn a_repeat_under_one_mate_hides_no_variant_and_no_fragment_of_the_other() {
    let mut a = random_seq(47, 20_000);
    let copy = a[5_300..5_460].to_vec();
    a[5_650..5_810].copy_from_slice(&copy);
    let (idx, mut sample) = (build(&[&a], &[], &[]), a.clone());
    sample[5_000] = diverged(&a[4_993..5_020], 1)[7];
    let reads: Vec<_> = (0..40)
        .map(|i| {
            let r1 = pack(&sample[4_905 + i..5_005 + i]);
            (r1, pack(&sample[5_300 + i..5_400 + i]).revcomp())
        })
        .collect();
    let cfg = AlignConfig {
        count_unique_only: true,
        ..AlignConfig::default()
    };
    let mut calls = ShortReadVcfAccumulator::new();
    for (r1, r2) in &reads {
        let (m1, m2) = align_pair_mates(&idx, r1, r2, &cfg);
        assert_eq!((m1.unwrap().nh, m2.unwrap().nh), (1, 2));
        let q = [b'I'; 100];
        calls.observe_pair(&idx.chroms, (m1.as_ref(), m2.as_ref()), (r1, r2), (&q, &q));
    }
    let recs = calls.finish(&idx.chroms, &ShortVcfConfig::default());
    let got: Vec<_> = recs.iter().map(|r| (r.pos_0b, r.gt.as_vcf_str())).collect();
    assert_eq!(got, [(5_000, "1/1")]);
    let loci = crate::align_pairs(&idx, &reads, &cfg).loci;
    assert!(loci.iter().all(Option::is_some));
}

/// R1 fits a gene and its copy; R2 has too many errors for a seed and is found only next to R1.
#[test]
fn a_mate_found_next_to_a_multimapper_is_one_too() {
    let (a, mut b) = (random_seq(53, 20_000), random_seq(59, 20_000));
    b[4_000..8_000].copy_from_slice(&a[4_000..8_000]);
    let (one, two) = (build(&[&a], &[], &[]), build(&[&a, &b], &[], &[]));
    let (r1, r2) = (&a[5_000..5_100], diverged(&a[5_250..5_350], 9));
    let r2_alone = |idx| align(idx, &r2, &[], &AlignConfig::default()).0;
    assert!(r2_alone(&one).is_none() && r2_alone(&two).is_none());
    for (idx, nh) in [(&one, 1), (&two, 2)] {
        let (m1, m2) = align(idx, r1, &r2, &AlignConfig::default());
        let (m1, m2) = (m1.unwrap(), m2.unwrap());
        assert_eq!((m1.nh, m2.nh, m2.start_pos()), (nh, nh, 5_250));
    }
}

/// Issue #407: fusion reads (`chr0` `GeneA` :: `chr1` `GeneB`) — both discordant pairs and
/// breakpoint-crossing reads — must not call false `PASS` SNVs or novel junctions on `GeneB'`.
#[test]
fn fusion_paralog_next_to_mate_calls_no_false_snvs_or_novel_junctions() {
    let (mut a, b) = (random_seq(701, 20_000), random_seq(702, 20_000));
    let mut paralog = b[8_000..8_500].to_vec();
    for i in (10..paralog.len()).step_by(17) {
        paralog[i] = b"CGTA"[b"ACGT".iter().position(|&x| x == paralog[i]).unwrap()];
    }
    a[5_500..5_502].copy_from_slice(b"GT");
    a[5_698..5_700].copy_from_slice(b"AG");
    a[5_700..6_200].copy_from_slice(&paralog);
    let idx = build(&[&a, &b], &[], &[]);
    let cfg = AlignConfig::default();
    let mut pairs = Vec::new();
    for i in 0..80usize {
        let r1 = pack(&a[5_050 + (i * 3) % 300..5_150 + (i * 3) % 300]);
        let r2 = pack(&b[8_050 + (i * 3) % 300..8_150 + (i * 3) % 300]).revcomp();
        pairs.push((r1, r2));
    }
    // Breakpoint-crossing reads (`a[..5500] + b[8000..]`) that would cis-splice `5500->5700`.
    for ov in (14..=60usize).step_by(2) {
        let r1 = pack(&[&a[5_500 - (100 - ov)..5_500], &b[8_000..8_000 + ov]].concat());
        let r2 = pack(&b[8_080..8_180]).revcomp();
        pairs.push((r1, r2));
    }
    let mut out_mates = Vec::new();
    pulsar_core::aligner::PairedStreamState::align_chunk(&idx, &pairs, &cfg, &mut out_mates);
    let (mut vcf, q) = (ShortReadVcfAccumulator::new(), [b'I'; 100]);
    for ((r1, r2), (m1, m2)) in pairs.iter().zip(&out_mates) {
        if let Some(m2u) = m2
            && m2u.chrom_id == 0
        {
            assert!(
                m2u.nh >= 2 && m2u.mapq() < 20,
                "moved mate must be low MAPQ"
            );
        }
        vcf.observe_pair(&idx.chroms, (m1.as_ref(), m2.as_ref()), (r1, r2), (&q, &q));
    }
    let recs = vcf.finish(&idx.chroms, &ShortVcfConfig::default());
    assert!(
        recs.iter()
            .all(|r| r.chrom_id != 0 || r.is_low_gq || r.is_rna_edit),
        "paralog-moved/cis-spliced fusion reads called false PASS SNVs: {recs:?}"
    );
    let sum = crate::align_pairs(&idx, &pairs, &cfg);
    assert!(
        sum.jaccard_rows.iter().all(|r| r.key.chrom_id() != 0),
        "fusion reads emitted false cis junctions into paralog: {:?}",
        sum.jaccard_rows
    );
}

/// Issue #411: 13–15 bp heterozygous and homozygous insertions (random, tandem-duplication, and
/// inside spliced exons) align without soft-clipping and are called `PASS` in `--out-vcf`.
#[test]
fn insertions_13_to_15bp_align_and_call_in_short_vcf() {
    let cfg = AlignConfig::default();
    let q = [b'I'; 100];
    for (ins_len, is_hom, tandem) in [
        (13usize, false, false),
        (14, false, false),
        (15, false, false),
        (15, true, false),
        (15, false, true),
    ] {
        let seed = 411 + ins_len as u64 + u64::from(is_hom) * 10 + u64::from(tandem) * 20;
        let seq = random_seq(seed, 12_000);
        let ins_seq = if tandem {
            seq[5_000 - ins_len..5_000].to_vec()
        } else {
            random_seq(900 + ins_len as u64, ins_len)
        };
        let mut alt = Vec::with_capacity(seq.len() + ins_len);
        alt.extend_from_slice(&seq[..5_000]);
        alt.extend_from_slice(&ins_seq);
        alt.extend_from_slice(&seq[5_000..]);
        let idx = build(&[&seq], &[], &[]);
        let mut vcf = ShortReadVcfAccumulator::new();
        for i in 0..40usize {
            let src = if is_hom || i % 2 == 0 { &alt } else { &seq };
            let off = 4_930 + (i * 2) % 58;
            let r1 = pack(&src[off..off + 100]);
            let r2 = pack(&src[off + 160..off + 260]).revcomp();
            let (m1, m2) = align_pair_mates(&idx, &r1, &r2, &cfg);
            if src.len() > seq.len() && (4_930..=4_985).contains(&off) {
                let m1u = m1.unwrap();
                assert_eq!(
                    m1u.indel_delta,
                    -i8::try_from(ins_len).unwrap(),
                    "len={ins_len} hom={is_hom} tandem={tandem} off={off} m1={m1u:?}"
                );
            }
            vcf.observe_pair(
                &idx.chroms,
                (m1.as_ref(), m2.as_ref()),
                (&r1, &r2),
                (&q, &q),
            );
        }
        let recs = vcf.finish(&idx.chroms, &ShortVcfConfig::default());
        let want_gt = if is_hom { "1/1" } else { "0/1" };
        let hit = recs.iter().find(|r| {
            !r.is_low_gq
                && !r.is_rna_edit
                && r.gt.as_vcf_str() == want_gt
                && r.alt_allele.len() == r.ref_allele.len() + ins_len
        });
        assert!(
            hit.is_some(),
            "missing {want_gt} PASS {ins_len}bp insertion (tandem={tandem}): {recs:?}"
        );
    }
}

/// Issue #411: 15 bp insertion inside a spliced read spanning an annotated intron.
#[test]
fn insertion_15bp_aligns_inside_spliced_read() {
    let mut sp_seq = random_seq(4_119, 12_000);
    sp_seq[5_300..5_302].copy_from_slice(b"GT");
    sp_seq[7_998..8_000].copy_from_slice(b"AG");
    let idx = build(&[&sp_seq], &[], &[two_exon_gene((8_000, 8_400))]);
    let ins15 = random_seq(999, 15);
    let r1 = [
        &sp_seq[5_245..5_275],
        &ins15,
        &sp_seq[5_275..5_300],
        &sp_seq[8_000..8_030],
    ]
    .concat();
    let m1 = align(&idx, &r1, &sp_seq[8_050..8_150], &AlignConfig::default())
        .0
        .unwrap();
    assert_eq!((m1.junc_cnt, m1.indel_delta), (1, -15));
}
