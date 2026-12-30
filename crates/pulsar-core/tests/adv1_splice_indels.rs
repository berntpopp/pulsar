//! Expanded Adv-1 (`P3.1` / `#421`): 288 stratified splice-boundary deletions (`>= 200`) across
//! donor/acceptor sides, `3n`/non-`3n` classes, short/medium/long lengths (`1..=12 bp`), and
//! three boundary regimes (`Edge`, `Adjacent`, `Interior`) on 4 held-out `ChaCha8Rng` seeds,
//! plus 32 splice-adjacent insertions verifying the H-B1 insertion block.

use pulsar_core::aligner::{IndexContig, IndexTranscript, MateAlignment, VariantSplicedIndex};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{ShortReadVcfAccumulator, ShortVcfConfig};
use pulsar_core::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};
use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

const HELD_OUT_SEEDS: [u64; 4] = [101, 202, 303, 404];
const E1_START: usize = 100;
const E1_END: usize = 300;
const E2_START: usize = 600;
const E2_END: usize = 800;
const ANCHOR: usize = 45;

#[derive(Clone, Copy)]
enum Side {
    Donor,
    Acceptor,
}

#[derive(Clone, Copy)]
enum Regime {
    Edge,
    Adjacent,
    Interior,
}

/// Non-homopolymer deterministic contig with canonical `GT..AG` intron `[E1_END, E2_START)`.
fn build_seeded_index(seed: u64) -> (VariantSplicedIndex, Vec<u8>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut seq = Vec::with_capacity(950);
    let mut prev = b'X';
    for _ in 0..950 {
        let mut b = b"ACGT"[rng.gen_range(0..4)];
        while b == prev {
            b = b"ACGT"[rng.gen_range(0..4)];
        }
        seq.push(b);
        prev = b;
    }
    seq[E1_END..E1_END + 2].copy_from_slice(b"GT");
    seq[E2_START - 2..E2_START].copy_from_slice(b"AG");
    if seq[E1_END - 1] == seq[E2_START] {
        seq[E2_START] = if seq[E1_END - 1] == b'A' { b'C' } else { b'A' };
    }
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![
            (
                u32::try_from(E1_START).unwrap_or(0),
                u32::try_from(E1_END).unwrap_or(0),
            ),
            (
                u32::try_from(E2_START).unwrap_or(0),
                u32::try_from(E2_END).unwrap_or(0),
            ),
        ],
    };
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chrAdv1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[tx],
    );
    (idx, seq)
}

/// Evaluate one spliced deletion (or insertion if `delta < 0`) at 12x clean-flank coverage.
fn count_pass_indels(
    idx: &VariantSplicedIndex,
    ref_seq: &[u8],
    side: Side,
    dist: usize,
    delta: i8,
) -> usize {
    let sp0_s = E1_END - ANCHOR;
    let sp1_e = E2_START + ANCHOR;
    let mut seq = [&ref_seq[sp0_s..E1_END], &ref_seq[E2_START..sp1_e]].concat();
    let len = usize::from(delta.unsigned_abs());
    let r_off = match side {
        Side::Donor => ANCHOR - dist - if delta > 0 { len } else { 0 },
        Side::Acceptor => ANCHOR + dist,
    };
    if delta > 0 {
        seq.drain(r_off..r_off + len);
    } else {
        seq.splice(r_off..r_off, std::iter::repeat_n(b'A', len));
    }
    let rlen = seq.len();
    let qual = vec![b'I'; rlen];
    let read = PackedRead2Bit::from_ascii(&seq, &qual);
    let mut mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, 0, 0, 0),
        (0, u16::try_from(rlen).unwrap_or(0)),
        AlignedSpan::new(
            u32::try_from(sp0_s).unwrap_or(0),
            u32::try_from(E1_END).unwrap_or(0),
            u16::try_from(ANCHOR).unwrap_or(0),
        ),
    );
    mate.spans[1] = AlignedSpan::new(
        u32::try_from(E2_START).unwrap_or(0),
        u32::try_from(sp1_e).unwrap_or(0),
        u16::try_from(ANCHOR).unwrap_or(0),
    );
    mate.span_cnt = 2;
    mate.junctions[0] = CandidateJunction::new(
        u32::try_from(E1_END).unwrap_or(0),
        u32::try_from(E2_START).unwrap_or(0),
        u16::try_from(ANCHOR).unwrap_or(0),
        u16::try_from(ANCHOR).unwrap_or(0),
        SpliceStrand::Forward,
    );
    mate.junc_cnt = 1;
    (mate.indel_r_pos, mate.indel_delta) = (u16::try_from(r_off).unwrap_or(0), delta);

    let mut acc = ShortReadVcfAccumulator::new();
    for _ in 0..12 {
        acc.observe_mate(&idx.chroms, &mate, &read, &qual);
    }
    acc.finish(&idx.chroms, &ShortVcfConfig::default())
        .into_iter()
        .filter(|r| !r.ref_allele.is_empty() && !r.is_low_gq && r.gt.is_called())
        .count()
}

#[derive(Default)]
struct StrataStats {
    total: usize,
    expected_pass: usize,
    tp: usize,
    fp: usize,
    donor: usize,
    acceptor: usize,
    mod3: usize,
    non_mod3: usize,
    short: usize,
    medium: usize,
    long: usize,
}

impl StrataStats {
    fn record(&mut self, side: Side, len: usize, want_pass: bool, got_pass: bool) {
        self.total += 1;
        match side {
            Side::Donor => self.donor += 1,
            Side::Acceptor => self.acceptor += 1,
        }
        if len.is_multiple_of(3) {
            self.mod3 += 1;
        } else {
            self.non_mod3 += 1;
        }
        match len {
            1..=2 => self.short += 1,
            3..=5 => self.medium += 1,
            _ => self.long += 1,
        }
        if want_pass {
            self.expected_pass += 1;
            self.tp += usize::from(got_pass);
        } else {
            self.fp += usize::from(got_pass);
        }
    }
}

#[test]
fn adv1_expanded_288_stratified_deletions_across_held_out_seeds() {
    let mut stats = StrataStats::default();
    for &seed in &HELD_OUT_SEEDS {
        let (idx, ref_seq) = build_seeded_index(seed);
        for side in [Side::Donor, Side::Acceptor] {
            for len in 1usize..=12 {
                let delta = i8::try_from(len).unwrap_or(1);
                for (regime, dist) in [
                    (Regime::Edge, 0),
                    (Regime::Adjacent, 1 + (len % 4)),
                    (Regime::Interior, 8 + (len % 9)),
                ] {
                    let eff_dist = match (side, regime) {
                        (Side::Acceptor, Regime::Edge) => (0..10)
                            .take_while(|&k| ref_seq[E2_START + k] == ref_seq[E2_START + len + k])
                            .count(),
                        _ => dist,
                    };
                    let want = match eff_dist {
                        0 => false,
                        1..=4 => !len.is_multiple_of(3),
                        _ => true,
                    };
                    let got = count_pass_indels(&idx, &ref_seq, side, dist, delta) > 0;
                    stats.record(side, len, want, got);
                }
            }
        }
    }
    assert_eq!(stats.total, 288);
    assert_eq!((stats.donor, stats.acceptor), (144, 144));
    assert_eq!((stats.mod3, stats.non_mod3), (96, 192));
    assert_eq!((stats.short, stats.medium, stats.long), (48, 72, 168));
    assert_eq!(stats.fp, 0, "Zero FPs allowed on edge or 3n-adjacent dels");
    assert_eq!(
        stats.tp, stats.expected_pass,
        "Expected 100% recall on clean-flank non-3n adjacent + interior dels"
    );
}

#[test]
fn adv1_splice_adjacent_insertions_blocked_on_held_out_seeds() {
    let mut fp = 0usize;
    for &seed in &HELD_OUT_SEEDS {
        let (idx, ref_seq) = build_seeded_index(seed);
        for side in [Side::Donor, Side::Acceptor] {
            for len in [2i8, 4, 5] {
                let dist = 1 + (usize::from(len.unsigned_abs()) % 4);
                fp += count_pass_indels(&idx, &ref_seq, side, dist, -len);
            }
        }
    }
    assert_eq!(
        fp, 0,
        "H-B1: multi-bp splice-adjacent insertions must stay blocked"
    );
}
