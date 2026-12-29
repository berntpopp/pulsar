//! Compaction exactness and memory-bound tests for `CoverageAccumulator`.
use rand::Rng as _;
use rand::SeedableRng as _;
use rand_chacha::ChaCha8Rng;

use super::tests::{bedgraph, mock_spliced_mate};
use super::*;

type MatePair = (Option<MateAlignment>, Option<MateAlignment>);

const CHROM_LENS: [u32; 3] = [5_000, 20_000, 1_000];
const NAMES: [&str; 3] = ["chrA", "chrB", "chrC"];

fn random_mate(rng: &mut ChaCha8Rng, chrom_id: u8, from: u32) -> MateAlignment {
    let chrom_len = CHROM_LENS[usize::from(chrom_id)];
    let mut spans = Vec::new();
    let mut pos = from.min(chrom_len);
    for _ in 0..rng.gen_range(1..=MAX_MATE_SPANS - 1) {
        let start = (pos + rng.gen_range(0..3) * rng.gen_range(0..400)).min(chrom_len);
        let end = (start + rng.gen_range(0..150)).min(chrom_len);
        spans.push((start, end));
        pos = end;
    }
    let mut m = mock_spliced_mate([1, 1, 2, 5][rng.gen_range(0..4)], &spans);
    m.chrom_id = chrom_id;
    m.is_rc = rng.gen_bool(0.5);
    m
}

fn random_pairs(seed: u64, n: usize) -> Vec<MatePair> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n)
        .map(|_| {
            let cid = rng.gen_range(0..3u8);
            let from = rng.gen_range(0..CHROM_LENS[usize::from(cid)]);
            let m1 = random_mate(&mut rng, cid, from);
            let m2_from = from.saturating_sub(100) + rng.gen_range(0..200);
            let cid2 = if rng.gen_bool(0.8) {
                cid
            } else {
                (cid + 1) % 3
            };
            let m2 = random_mate(&mut rng, cid2, m2_from);
            match rng.gen_range(0..4) {
                0 => (Some(m1), None),
                1 => (None, Some(m2)),
                _ => (Some(m1), Some(m2)),
            }
        })
        .collect()
}

fn random_transcripts(seed: u64) -> Vec<QuantTranscript> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..24)
        .map(|i| {
            let cid = rng.gen_range(0..3u8);
            let len = CHROM_LENS[usize::from(cid)];
            let mut s = rng.gen_range(0..len);
            let exons = (0..rng.gen_range(1..4))
                .map(|_| {
                    let e = (s + rng.gen_range(1..300)).min(len);
                    let ex = (s, e);
                    s = (e + rng.gen_range(50..600)).min(len);
                    ex
                })
                .collect();
            QuantTranscript {
                transcript_id: format!("tx{i}"),
                gene_id: format!("G{}", i % 9),
                gene_name: format!("N{}", i % 9),
                chrom_id: cid,
                strand: if rng.gen_bool(0.5) {
                    SpliceStrand::Forward
                } else {
                    SpliceStrand::Reverse
                },
                exons,
            }
        })
        .collect()
}

/// `BedGraph` text from a per-base depth array of the recorded spans.
fn naive_bedgraph(pairs: &[MatePair]) -> String {
    let mut acc = CoverageAccumulator {
        compact_at: usize::MAX,
        ..CoverageAccumulator::new(CHROM_LENS.len())
    };
    acc.record_mates(pairs);
    let mut out = String::new();
    for (cid, spans) in acc.chrom_spans.iter().enumerate() {
        let mut depth = vec![(0u32, 0u32); CHROM_LENS[cid] as usize];
        for p in spans {
            let (s, len) = ((p >> 32) as usize, (p & END_MASK) as usize);
            for d in &mut depth[s..s + len] {
                *d = (d.0 + 1, d.1 + u32::from(p & Q10_BIT != 0));
            }
        }
        let mut pos = 0;
        for run in depth.chunk_by(|a, b| a == b) {
            if run[0].0 > 0 {
                let _ = writeln!(
                    out,
                    "{}\t{pos}\t{}\t{}",
                    NAMES[cid],
                    pos + run.len(),
                    run[0].0
                );
            }
            pos += run.len();
        }
    }
    out
}

fn run(
    pairs: &[MatePair],
    disjoint: &[DisjointExonInterval],
    compact_at: usize,
) -> (CoverageSummary, String) {
    let mut acc = CoverageAccumulator {
        compact_at,
        ..CoverageAccumulator::new(CHROM_LENS.len())
    };
    for chunk in pairs.chunks(37) {
        acc.record_mates(chunk);
    }
    let text = bedgraph(&mut acc, &NAMES);
    (acc.finish(disjoint, &CHROM_LENS.map(|l| l as usize)), text)
}

#[test]
fn compaction_is_byte_identical_to_unbounded_buffer() {
    for seed in 0..4u64 {
        let pairs = random_pairs(seed, 3_000);
        let disjoint = build_disjoint_exons(CHROM_LENS.len(), &random_transcripts(seed));
        let (reference, text) = run(&pairs, &disjoint, usize::MAX);
        assert_eq!(text, naive_bedgraph(&pairs));
        assert!(reference.auc_q10 > 0 && reference.auc_q10 < reference.auc_all);
        assert!(!reference.intron_retention.is_empty() && !reference.dog_readthrough.is_empty());
        for compact_at in [1, 7, 256] {
            let (got, got_text) = run(&pairs, &disjoint, compact_at);
            assert_eq!(got, reference, "seed {seed} compact_at {compact_at}");
            assert_eq!(got_text, text);
            assert_eq!(
                format_disjoint_exon_tsv(&got.exon_coverage, &NAMES),
                format_disjoint_exon_tsv(&reference.exon_coverage, &NAMES)
            );
        }
    }
}

#[test]
fn buffered_elements_do_not_grow_with_read_count() {
    let fragments = random_pairs(99, 20);
    let mut acc = CoverageAccumulator {
        compact_at: 64,
        ..CoverageAccumulator::new(CHROM_LENS.len())
    };
    for _ in 0..5_000 {
        acc.record_mates(&fragments);
    }
    let buffered: usize = acc.chrom_spans.iter().map(Vec::len).sum::<usize>()
        + acc.chrom_deltas.iter().map(Vec::len).sum::<usize>();
    // 20 fragments have <= 20 * 2 * 2 * MAX_MATE_SPANS distinct boundaries; 5_000 repeats must not add more.
    assert!(
        buffered <= 3 * (64 + 20 * 4 * MAX_MATE_SPANS),
        "buffered {buffered}"
    );
    let (reference, text) = run(&vec![fragments; 5_000].concat(), &[], usize::MAX);
    assert_eq!(bedgraph(&mut acc, &NAMES), text);
    assert_eq!(acc.finish(&[], &CHROM_LENS.map(|l| l as usize)), reference);
}

#[test]
fn disjoint_segments_sweep_and_long_intron_active_list_match_naive() {
    let exons = [(10, 50), (20, 40), (30, 70), (70, 90), (100, 120), (10, 50)];
    assert_eq!(
        split_into_disjoint_segments(&exons),
        vec![
            (10, 20),
            (20, 30),
            (30, 40),
            (40, 50),
            (50, 70),
            (70, 90),
            (100, 120)
        ]
    );
    // One 2 Mbp intron pinning a naive cursor across 500 short nested introns.
    let mut pieces = vec![(1_000u32, 2_001_000u32, 0usize)];
    for i in 1..=500u32 {
        pieces.push((2_000 + i * 3_000, 2_500 + i * 3_000, i as usize));
    }
    pieces.sort_unstable();
    let mut totals = vec![(0u64, 0u64); 501];
    let mut naive = vec![(0u64, 0u64); 501];
    let (mut cursor, mut active) = (0usize, Vec::new());
    for i in 0..500u32 {
        let seg = (2_100 + i * 3_000, 2_600 + i * 3_000);
        accumulate_subinterval_overlaps(
            &pieces,
            &mut totals,
            (&mut cursor, &mut active),
            seg,
            (4, 3),
        );
        for &(s, e, t) in &pieces {
            let (os, oe) = (seg.0.max(s), seg.1.min(e));
            if os < oe {
                naive[t].0 += u64::from(oe - os) * 4;
                naive[t].1 += u64::from(oe - os) * 3;
            }
        }
    }
    assert_eq!(totals, naive);
    assert!(
        active.len() <= 2,
        "expired pieces must be evicted: {}",
        active.len()
    );
}
