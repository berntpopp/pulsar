//! Oracle tests: the by-value [`reduce_splice_shards`] must equal the pre-#363 borrowing reduce
//! exactly while reusing the shards' tile allocations (no second copy of the tensor).

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rustc_hash::FxHashSet;

use super::*;

const PARTS: u64 = 64;

/// Verbatim pre-change reduce (borrows every shard while building fresh merged tiles).
fn reduce_ref(shards: &[SpliceTensorShard]) -> ReducedSpliceTensor {
    let (j_cap, d_cap) = shards.iter().fold((0, 0), |(j, d), s| {
        (j.max(s.junctions.len()), d.max(s.delta_tiles.len()))
    });
    let mut acc = SpliceTensorShard {
        cfg: SpliceTensorConfig::default(),
        junctions: FxHashMap::with_capacity_and_hasher(j_cap, FxBuildHasher),
        delta_tiles: FxHashMap::with_capacity_and_hasher(d_cap, FxBuildHasher),
    };
    for sh in shards {
        acc.merge_part_from(sh, 0, 1);
    }
    let (mut junctions, mut merged_deltas) = (acc.junctions, acc.delta_tiles);
    junctions.retain(|k, a| k.strand() != SpliceStrand::NonCanonical || a.split >= 3);
    let mut tile_keys: Vec<(u8, u32)> = merged_deltas.keys().copied().collect();
    tile_keys.sort_unstable();
    let mut cov_tiles = FxHashMap::with_capacity_and_hasher(tile_keys.len(), FxBuildHasher);
    let (mut cur_chrom, mut running) = (u8::MAX, 0i64);
    for tk in tile_keys {
        if tk.0 != cur_chrom {
            (cur_chrom, running) = (tk.0, 0);
        }
        if let Some(d_tile) = merged_deltas.remove(&tk) {
            let mut c_tile = vec![0u32; TILE_LEN];
            for (dst, &dv) in c_tile.iter_mut().zip(&d_tile) {
                running += i64::from(dv);
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "test"
                )]
                {
                    *dst = running.max(0) as u32;
                }
            }
            cov_tiles.insert(tk, c_tile);
        }
    }
    ReducedSpliceTensor {
        junctions,
        cov_tiles,
    }
}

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
                juncs.push(CandidateJunction::new(pos, pos + 2_000, l, r, strand));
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
            acc.merge_part_from(sub, p as u64, PARTS);
        }
    }
    parts
}

#[test]
fn by_value_reduce_matches_borrowing_oracle_on_random_multi_chrom_shards() {
    for seed in 0..6u64 {
        for disjoint in [true, false] {
            let (want, got) = (
                reduce_ref(&shards(seed, disjoint)),
                reduce_splice_shards(shards(seed, disjoint)),
            );
            assert_eq!(
                want.junctions, got.junctions,
                "seed {seed} disjoint {disjoint}"
            );
            assert_eq!(
                want.cov_tiles, got.cov_tiles,
                "seed {seed} disjoint {disjoint}"
            );
            let rows =
                |t: &ReducedSpliceTensor| compute_fraser2_jaccard(t, DEFAULT_JACCARD_PSEUDOCOUNT);
            assert_eq!(format!("{:?}", rows(&want)), format!("{:?}", rows(&got)));
            let events =
                |t: &ReducedSpliceTensor| format!("{:?}", extract_outrigger_se_mxe(t, 5_000));
            assert_eq!(events(&want), events(&got));
        }
    }
    assert!(reduce_splice_shards([]).cov_tiles.is_empty());
}

/// Peak live tiles = input tiles + tiles freshly allocated by the reduce (input tiles stay alive
/// until merged; a moved tile keeps its heap pointer).
#[test]
fn disjoint_reduce_allocates_no_second_tile_copy() {
    let input = shards(7, true);
    let in_tiles: usize = input.iter().map(|s| s.delta_tiles.len()).sum();
    let ptrs: FxHashSet<usize> = input
        .iter()
        .flat_map(|s| s.delta_tiles.values().map(|t| t.as_ptr() as usize))
        .collect();
    let fresh = |t: &ReducedSpliceTensor| {
        t.cov_tiles
            .values()
            .filter(|c| !ptrs.contains(&(c.as_ptr() as usize)))
            .count()
    };
    let old_fresh = fresh(&reduce_ref(&input));
    let new = reduce_splice_shards(input);
    let new_fresh = fresh(&new);
    eprintln!(
        "tiles in {in_tiles}; peak live old >= {} new = {}",
        in_tiles + old_fresh,
        in_tiles + new_fresh
    );
    assert_eq!((new.cov_tiles.len(), new_fresh), (in_tiles, 0));
    assert_eq!(old_fresh, in_tiles);
}
