//! Lock-free two-stage write-combining radix binning under Zipfian RNA-seq skew (Smoke Test 1).

use std::sync::atomic::{AtomicUsize, Ordering};

use rayon::prelude::*;

use crate::seq::BucketSortKey;

const STAGING_SLOTS: usize = 4; // 4 * 16 B = 64 B exact hardware cache line

/// 64-byte cache-line-aligned write-combining staging block (`4 x BucketSortKey`).
#[repr(C, align(64))]
#[derive(Debug, Clone, Copy)]
pub struct CacheAlignedStagingBlock {
    /// Four 16-byte keys filling one 64-byte L1d/L2 cache line.
    pub slots: [BucketSortKey; STAGING_SLOTS],
}

const _: () = assert!(size_of::<CacheAlignedStagingBlock>() == 64);

/// Configuration for two-stage radix binning and heavy-hitter sub-sharding.
#[derive(Debug, Clone, Copy)]
pub struct BinningConfig {
    /// Primary radix width (`12 -> 4,096` buckets).
    pub num_buckets_log2: u32,
    /// Maximum items per downstream L2-resident `BucketWorkUnit` (`4,096 -> 64 KiB`).
    pub heavy_hitter_threshold: usize,
}

impl Default for BinningConfig {
    fn default() -> Self {
        Self {
            num_buckets_log2: 12,
            heavy_hitter_threshold: 4_096,
        }
    }
}

/// Disjoint L2-sized slice (`<= heavy_hitter_threshold`) ready for Stage 2/3 template alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BucketWorkUnit {
    /// Inclusive start index in `ShardedBucketWorkspace::sorted_keys`.
    pub start: usize,
    /// Exclusive end index in `ShardedBucketWorkspace::sorted_keys`.
    pub end: usize,
    /// Primary radix bucket ID (`0 .. 2^num_buckets_log2`).
    pub primary_bucket: u32,
}

/// Partitioned, deterministically sorted workspace produced by `two_stage_radix_bin`.
#[derive(Debug)]
pub struct ShardedBucketWorkspace {
    /// Contiguous bucket-partitioned keys sorted by `(sort_key, frag_id)` within each unit.
    pub sorted_keys: Vec<BucketSortKey>,
    /// L2-capped work units (`end - start <= heavy_hitter_threshold`).
    pub work_units: Vec<BucketWorkUnit>,
}

struct ThreadSlab {
    data: Vec<BucketSortKey>,
    offsets: Vec<usize>,
    counts: Vec<usize>,
}

const ZERO_KEY: BucketSortKey = BucketSortKey {
    sort_key: 0,
    frag_id: 0,
    flags: 0,
    read_len_r1: 0,
    read_len_r2: 0,
};

/// Partition and sort `keys` with zero atomic contention and heavy-hitter sub-sharding (the `H1`
/// benchmark kernel).
#[must_use]
pub fn two_stage_radix_bin(keys: &[BucketSortKey], cfg: BinningConfig) -> ShardedBucketWorkspace {
    if keys.is_empty() {
        return ShardedBucketWorkspace {
            sorted_keys: Vec::new(),
            work_units: Vec::new(),
        };
    }
    two_stage_radix_bin_in_pool(keys, cfg)
}

fn two_stage_radix_bin_in_pool(
    keys: &[BucketSortKey],
    cfg: BinningConfig,
) -> ShardedBucketWorkspace {
    let log2 = cfg.num_buckets_log2.clamp(1, 20);
    let num_buckets = 1usize << log2;
    let threads = rayon::current_num_threads().max(1);
    let chunk_len = keys.len().div_ceil(threads).max(1_024);

    // Stage 1: Zero-atomic thread-local histogram + reusable per-thread 64B write-combining scatter.
    let zero_block = CacheAlignedStagingBlock {
        slots: [ZERO_KEY; STAGING_SLOTS],
    };
    let slabs: Vec<ThreadSlab> = keys
        .par_chunks(chunk_len)
        .map_init(
            || (vec![zero_block; num_buckets], vec![0u8; num_buckets]),
            |(wc_buf, fill), chunk| scatter_chunk_wc(chunk, log2, wc_buf, fill),
        )
        .collect();

    let mut bucket_totals = vec![0usize; num_buckets];
    for slab in &slabs {
        for (tot, &cnt) in bucket_totals.iter_mut().zip(&slab.counts) {
            *tot += cnt;
        }
    }

    let mut global_starts = Vec::with_capacity(num_buckets + 1);
    let mut acc = 0usize;
    for &tot in &bucket_totals {
        global_starts.push(acc);
        acc += tot;
    }
    global_starts.push(acc);

    let hh = cfg.heavy_hitter_threshold.max(1);
    let mut sorted_keys = vec![ZERO_KEY; keys.len()];
    let bucket_slices = split_disjoint_buckets(&mut sorted_keys, &bucket_totals);

    // Stage 2: Gather and globally sort each bucket before partitioning heavy buckets into L2 WorkUnits.
    let (heavy_buckets, light_buckets): (Vec<_>, Vec<_>) = bucket_slices
        .into_iter()
        .enumerate()
        .filter(|(_, dst)| !dst.is_empty())
        .partition(|(_, dst)| dst.len() > hh);
    rayon::join(
        || {
            heavy_buckets
                .into_par_iter()
                .with_max_len(1)
                .for_each(|(b, dst)| {
                    gather_bucket(b, dst, &slabs);
                    dst.par_sort_unstable_by_key(|k| (k.sort_key, k.frag_id));
                });
        },
        || {
            light_buckets.into_par_iter().for_each(|(b, dst)| {
                gather_bucket(b, dst, &slabs);
                if dst.len() > 1 {
                    dst.sort_unstable_by_key(|k| (k.sort_key, k.frag_id));
                }
            });
        },
    );
    let work_units = build_work_units(&global_starts, hh);

    ShardedBucketWorkspace {
        sorted_keys,
        work_units,
    }
}

fn gather_bucket(b: usize, dst: &mut [BucketSortKey], slabs: &[ThreadSlab]) {
    let mut cursor = 0usize;
    for slab in slabs {
        let cnt = slab.counts[b];
        if cnt > 0 {
            let src = slab.offsets[b];
            dst[cursor..cursor + cnt].copy_from_slice(&slab.data[src..src + cnt]);
            cursor += cnt;
        }
    }
}

fn scatter_chunk_wc(
    chunk: &[BucketSortKey],
    num_buckets_log2: u32,
    staging: &mut [CacheAlignedStagingBlock],
    fill: &mut [u8],
) -> ThreadSlab {
    let num_buckets = staging.len();
    let mut counts = vec![0usize; num_buckets];
    for k in chunk {
        counts[k.primary_bucket(num_buckets_log2)] += 1;
    }
    let mut offsets = Vec::with_capacity(num_buckets);
    let mut acc = 0usize;
    for &c in &counts {
        offsets.push(acc);
        acc += c;
    }

    let mut data = vec![ZERO_KEY; chunk.len()];
    let mut write_pos = offsets.clone();

    for &k in chunk {
        let b = k.primary_bucket(num_buckets_log2);
        let idx = usize::from(fill[b]);
        staging[b].slots[idx] = k;
        if idx + 1 == STAGING_SLOTS {
            let dst = write_pos[b];
            data[dst..dst + STAGING_SLOTS].copy_from_slice(&staging[b].slots);
            write_pos[b] = dst + STAGING_SLOTS;
            fill[b] = 0;
        } else {
            #[expect(clippy::cast_possible_truncation, reason = "idx + 1 < 4 fits in u8")]
            {
                fill[b] = (idx + 1) as u8;
            }
        }
    }

    for (b, rem_u8) in fill.iter_mut().enumerate() {
        let rem = usize::from(*rem_u8);
        if rem > 0 {
            let dst = write_pos[b];
            data[dst..dst + rem].copy_from_slice(&staging[b].slots[..rem]);
            *rem_u8 = 0;
        }
    }

    ThreadSlab {
        data,
        offsets,
        counts,
    }
}

fn split_disjoint_buckets<'a>(
    mut rest: &'a mut [BucketSortKey],
    lengths: &[usize],
) -> Vec<&'a mut [BucketSortKey]> {
    let mut out = Vec::with_capacity(lengths.len());
    for &len in lengths {
        let (head, tail) = rest.split_at_mut(len);
        out.push(head);
        rest = tail;
    }
    out
}

fn build_work_units(global_starts: &[usize], max_unit: usize) -> Vec<BucketWorkUnit> {
    let num_buckets = global_starts.len().saturating_sub(1);
    let mut units = Vec::with_capacity(num_buckets);
    for b in 0..num_buckets {
        let mut s = global_starts[b];
        let end = global_starts[b + 1];
        #[expect(
            clippy::cast_possible_truncation,
            reason = "num_buckets <= 2^20 fits in u32"
        )]
        let primary_bucket = b as u32;
        while s < end {
            let u_end = (s + max_unit).min(end);
            units.push(BucketWorkUnit {
                start: s,
                end: u_end,
                primary_bucket,
            });
            s = u_end;
        }
    }
    units
}

/// Contention Baseline B (Smoke Test 1): shared `AtomicUsize` per-bucket cursor across threads.
///
/// Demonstrates cross-CCD MESIF cache-line invalidation stalls under Zipfian skew (`alpha >= 1.15`).
#[must_use]
pub fn atomic_cursor_bin_baseline(
    keys: &[BucketSortKey],
    cfg: BinningConfig,
) -> Vec<BucketSortKey> {
    if keys.is_empty() {
        return Vec::new();
    }
    let log2 = cfg.num_buckets_log2.clamp(1, 20);
    let num_buckets = 1usize << log2;
    let counts: Vec<AtomicUsize> = (0..num_buckets).map(|_| AtomicUsize::new(0)).collect();
    keys.par_iter().for_each(|k| {
        counts[k.primary_bucket(log2)].fetch_add(1, Ordering::Relaxed);
    });

    let mut totals = Vec::with_capacity(num_buckets);
    let mut offsets = Vec::with_capacity(num_buckets);
    let mut acc = 0usize;
    for c in &counts {
        let n = c.load(Ordering::Relaxed);
        totals.push(n);
        offsets.push(acc);
        acc += n;
    }
    let cursors: Vec<AtomicUsize> = offsets.into_iter().map(AtomicUsize::new).collect();

    // Safe lock-free baseline collection: compute atomic destination index per item, then place.
    let placed: Vec<(usize, BucketSortKey)> = keys
        .par_iter()
        .map(|&k| {
            let dst = cursors[k.primary_bucket(log2)].fetch_add(1, Ordering::Relaxed);
            (dst, k)
        })
        .collect();

    let mut out = vec![ZERO_KEY; keys.len()];
    for (dst, k) in placed {
        out[dst] = k;
    }
    // Un-subsharded 1-bucket-per-task sort (demonstrates Zipf tail stall without sub-sharding).
    split_disjoint_buckets(&mut out, &totals)
        .into_par_iter()
        .for_each(|dst| dst.sort_unstable_by_key(|k| (k.sort_key, k.frag_id)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heavy_bucket_is_globally_sorted_across_work_units() {
        let keys: Vec<BucketSortKey> = (0..500u32)
            .rev()
            .map(|i| BucketSortKey {
                sort_key: u64::from(i % 37),
                frag_id: i,
                flags: 0,
                read_len_r1: 100,
                read_len_r2: 100,
            })
            .collect();
        let cfg = BinningConfig {
            num_buckets_log2: 4,
            heavy_hitter_threshold: 64,
        };
        let ws = two_stage_radix_bin(&keys, cfg);
        assert!(ws.work_units.len() > 1);
        for w in ws.sorted_keys.windows(2) {
            assert!((w[0].sort_key, w[0].frag_id) <= (w[1].sort_key, w[1].frag_id));
        }
        let clamped = two_stage_radix_bin(
            &keys[..16],
            BinningConfig {
                num_buckets_log2: 40,
                ..cfg
            },
        );
        assert_eq!(clamped.sorted_keys.len(), 16);
    }

    /// Sort `keys` by `(sort_key, frag_id)` and cut them into work units: the oracle of
    /// [`two_stage_radix_bin`]. The bucket is the top bits of `sort_key`, so
    /// one parallel sort partitions as well.
    fn sort_into_work_units(
        mut keys: Vec<BucketSortKey>,
        cfg: BinningConfig,
    ) -> ShardedBucketWorkspace {
        keys.par_sort_unstable_by_key(|k| (k.sort_key, k.frag_id));
        let bucket = |k: &BucketSortKey| k.primary_bucket(cfg.num_buckets_log2.clamp(1, 20));
        let (mut work_units, mut start) = (Vec::new(), 0usize);
        for run in keys.chunk_by(|a, b| bucket(a) == bucket(b)) {
            #[expect(clippy::cast_possible_truncation, reason = "bucket < 2^20 fits in u32")]
            let primary_bucket = bucket(&run[0]) as u32;
            for unit in run.chunks(cfg.heavy_hitter_threshold.max(1)) {
                let end = start + unit.len();
                work_units.push(BucketWorkUnit {
                    start,
                    end,
                    primary_bucket,
                });
                start = end;
            }
        }
        ShardedBucketWorkspace {
            sorted_keys: keys,
            work_units,
        }
    }

    #[test]
    fn sort_into_work_units_equals_radix_binning() {
        use crate::seq::mix64;
        for (n, log2, cap) in [
            (0u32, 12, 64),
            (1, 12, 64),
            (20_000, 12, 256),
            (20_000, 4, 64),
            (3_000, 40, 0),
        ] {
            let keys: Vec<BucketSortKey> = (0..n)
                .map(|i| {
                    let h = mix64(u64::from(i));
                    BucketSortKey {
                        // 40 % in one heavy bucket, with duplicated sort keys.
                        sort_key: if i % 5 < 2 { h & 0xFFF } else { h & !0xFF },
                        frag_id: i,
                        flags: 0,
                        read_len_r1: 100,
                        read_len_r2: 90,
                    }
                })
                .collect();
            let cfg = BinningConfig {
                num_buckets_log2: log2,
                heavy_hitter_threshold: cap,
            };
            let (radix, sorted) = (
                two_stage_radix_bin(&keys, cfg),
                sort_into_work_units(keys.clone(), cfg),
            );
            assert_eq!(sorted.sorted_keys, radix.sorted_keys, "n={n} log2={log2}");
            assert_eq!(sorted.work_units, radix.work_units, "n={n} log2={log2}");
        }
    }

    #[test]
    fn local_bucket_u16_and_virtual_coord_roundtrip() {
        use crate::aligner::{pack_virtual_coord, unpack_virtual_coord};
        use crate::index::{INDEX_SHARDS_LOG2, compute_num_buckets_log2, scatter_seed_chunk};
        for bucket_bits in [27u32, 28] {
            let (local_bits, mask) = (bucket_bits - INDEX_SHARDS_LOG2, (1usize << bucket_bits) - 1);
            let local_max = (1usize << local_bits) - 1;
            for (i, s_id, low) in [(1u32, 17usize, 9), (2, 99, 77), (3, 4095, 65_535)] {
                let b = (s_id << local_bits) | (low & local_max);
                let slab = scatter_seed_chunk(&[((b as u64) << 34, 0, i, false)], mask, local_bits);
                let pos = slab.offsets[s_id] as usize;
                assert_eq!((s_id << local_bits) | usize::from(slab.local_b[pos]), b);
                assert_eq!(slab.records[pos].flat_coord(), i);
            }
        }
        for win_id in [0u32, 262_143, 262_144, 300_000, 524_287, 1_310_719] {
            for offset in [0u16, 1, 160, 319, 511] {
                let packed = pack_virtual_coord(win_id, offset).unwrap();
                assert_eq!(unpack_virtual_coord(packed), (win_id, offset));
            }
        }
        // Pin GRCh38 bucket sizing: standard mode -> 2^27 (8 GiB), low_mem -> 2^26 (4 GiB)
        let grch38_bp = 3_088_286_401usize;
        let vwins = 611_826usize;
        assert_eq!(
            compute_num_buckets_log2(grch38_bp.div_ceil(7) + vwins * 6),
            27
        );
        assert_eq!(
            compute_num_buckets_log2(grch38_bp.div_ceil(14) + vwins * 6),
            26
        );
        let odd_hash = 1u64 << 63;
        let mut raw = vec![
            (odd_hash, 0u8, 100u32 + 79, false), // [79, 100) ends at exon start 100 -> dropped
            (odd_hash, 0u8, 100u32 + 80, false), // [80, 101) overlaps exon [100, 200) by 1bp -> kept
            (odd_hash, 0u8, 100u32 + 199, false), // [199, 220) overlaps exon [100, 200) by 1bp -> kept
            (odd_hash, 0u8, 100u32 + 200, false), // [200, 221) starts at exon end 200 -> dropped
        ];
        crate::index::thin_non_exonic_seeds(&mut raw, 0, 100, &[(100, 200)]);
        assert_eq!(raw.len(), 2);
        assert_eq!((raw[0].2, raw[1].2), (180, 299));
    }
}
