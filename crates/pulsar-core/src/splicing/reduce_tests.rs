//! Oracle tests for [`reduce_splice_shards`]: the 64-way partitioned stream layout reduces to the
//! same tensor as raw overlapping shards, and `unsplit_at` is the exact prefix-summed coverage
//! (the value the former 64/1,024 bp coverage tiles returned at every position).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use super::*;

const PARTS: u64 = 64;

fn random_sub_shard(rng: &mut ChaCha8Rng) -> SpliceTensorShard {
    let mut sh = SpliceTensorShard::new(SpliceTensorConfig::default());
    for _ in 0..rng.gen_range(50..400) {
        let chrom = rng.gen_range(0..4u8);
        let mut pos = rng.gen_range(0..300_000u32);
        let (mut spans, mut juncs) = (Vec::new(), Vec::new());
        for i in 0..rng.gen_range(1..4) {
            // Rare multi-kbp blocks exercise interior (all-zero delta) tiles.
            let len = if rng.gen_bool(0.05) {
                rng.gen_range(1_500..5_000)
            } else {
                rng.gen_range(5..300)
            };
            if i > 0 {
                let strand = SpliceStrand::from_bits(rng.gen_range(0..4));
                let (l, r) = (rng.gen_range(0..30), rng.gen_range(0..30));
                juncs.push(CandidateJunction {
                    ambiguous: rng.gen_bool(0.3),
                    ..CandidateJunction::new(pos, pos + 2_000, l, r, strand)
                });
                pos += 2_000;
            }
            spans.push(AlignedSpan::new(
                pos,
                pos + len,
                u16::try_from(len.min(300)).unwrap_or(0),
            ));
            pos += len;
        }
        let hap = [
            HaplotypeTag::Unknown,
            HaplotypeTag::AltH1,
            HaplotypeTag::RefH2,
        ][rng.gen_range(0..3)];
        sh.observe_raw(chrom, hap, &spans, &juncs);
        if rng.gen_bool(0.1) {
            let key = PackedJunctionKey::new(chrom, pos, pos + 900, SpliceStrand::NonCanonical);
            sh.add_direct_junction_count(key.unwrap_or(PackedJunctionKey(0)), rng.gen_range(1..5));
            sh.add_direct_unsplit_site_count(chrom, pos, rng.gen_range(0..3));
        }
    }
    sh
}

/// `PairedStreamState` layout (`disjoint`: 64 key-partitioned accumulators) or raw overlapping shards.
fn shards(seed: u64, disjoint: bool) -> Vec<SpliceTensorShard> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let subs: Vec<_> = (0..12).map(|_| random_sub_shard(&mut rng)).collect();
    if !disjoint {
        return subs;
    }
    let mut parts: Vec<_> = (0..PARTS)
        .map(|_| SpliceTensorShard::new(SpliceTensorConfig::default()))
        .collect();
    for (p, acc) in parts.iter_mut().enumerate() {
        for sub in &subs {
            acc.merge_part_from(sub, p as u64, PARTS, true);
        }
    }
    parts
}

#[test]
fn partitioned_and_raw_shards_reduce_identically() {
    for seed in 0..6u64 {
        let (want, got) = (
            reduce_splice_shards(shards(seed, false)),
            reduce_splice_shards(shards(seed, true)),
        );
        assert_eq!(want.junctions, got.junctions, "seed {seed}");
        assert_eq!(want.cov_steps, got.cov_steps, "seed {seed}");
        let rows =
            |t: &ReducedSpliceTensor| compute_fraser2_jaccard(t, DEFAULT_JACCARD_PSEUDOCOUNT);
        assert_eq!(format!("{:?}", rows(&want)), format!("{:?}", rows(&got)));
        let events = |t: &ReducedSpliceTensor| format!("{:?}", extract_outrigger_se_mxe(t, 5_000));
        assert_eq!(events(&want), events(&got));
    }
    assert_eq!(reduce_splice_shards([]).cov_steps.len(), 0);
}

/// `unsplit_at` is the true prefix-summed coverage at every position: span bounds, their
/// neighbours, and random (mostly uncovered) positions all match a flat per-position sum.
#[test]
fn unsplit_at_equals_flat_prefix_coverage() {
    let input = shards(11, false);
    let mut flat = std::collections::BTreeMap::<(u8, u32), i64>::new();
    for sh in &input {
        for (c, c8) in (0..sh.deltas.n_chroms()).zip(0..=u8::MAX) {
            for (pos, d) in sh.deltas.chrom_iter(c) {
                *flat.entry((c8, pos)).or_default() += i64::from(d);
            }
        }
    }
    // (chrom, pos, coverage from pos on) at every delta position, in order
    let mut run = (u8::MAX, 0i64);
    let steps: Vec<(u8, u32, i64)> = flat
        .iter()
        .map(|(&(c, p), &d)| {
            run = (c, if run.0 == c { run.1 + d } else { d });
            (c, p, run.1)
        })
        .collect();
    let red = reduce_splice_shards(input);
    let mut rng = ChaCha8Rng::seed_from_u64(3);
    let probes: Vec<(u8, u32)> = flat
        .keys()
        .flat_map(|&(c, p)| [(c, p.saturating_sub(1)), (c, p), (c, p + 1)])
        .chain((0..2_000).map(|_| (rng.gen_range(0..5u8), rng.gen_range(0..320_000u32))))
        .collect();
    for (c, p) in probes {
        let i = steps.partition_point(|&(sc, sp, _)| (sc, sp) <= (c, p));
        let want = if i > 0 && steps[i - 1].0 == c {
            steps[i - 1].2
        } else {
            0
        };
        assert_eq!(
            i64::from(red.unsplit_at(c, p)),
            want.max(0),
            "chrom {c} pos {p}"
        );
    }
}

#[test]
fn observe_raw_deduplicates_fragments_with_more_than_16_junctions() {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    let mut juncs: Vec<CandidateJunction> = (0..24u32)
        .map(|i| {
            let d = 1_000 + i * 500;
            CandidateJunction::new(d, d + 200, 20, 20, SpliceStrand::Forward)
        })
        .collect();
    // Duplicate both early (<16) and spilled (>=16) junctions, including ambiguous duplicates.
    for idx in [0usize, 15, 16, 20, 23] {
        let mut dup = juncs[idx];
        dup.ambiguous = idx >= 16;
        juncs.push(dup);
    }
    shard.observe_raw(0, HaplotypeTag::AltH1, &[], &juncs);
    let red = reduce_splice_shards([shard]);
    assert_eq!(red.junctions.len(), 24);
    for (k, acc) in &red.junctions {
        assert_eq!(
            (acc.split, acc.ambiguous, acc.h1_alt),
            (1, 0, 1),
            "junction {}..{} must count once and stay unambiguous",
            k.donor_pos(),
            k.acceptor_pos()
        );
    }
}
