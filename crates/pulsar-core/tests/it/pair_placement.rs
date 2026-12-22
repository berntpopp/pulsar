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
