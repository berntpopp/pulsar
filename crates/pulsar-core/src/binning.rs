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
    /// Worker thread count (`0` uses global Rayon pool).
    pub num_threads: usize,
}

impl Default for BinningConfig {
    fn default() -> Self {
        Self {
            num_buckets_log2: 12,
            heavy_hitter_threshold: 4_096,
            num_threads: 0,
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

fn run_in_thread_pool<T: Send>(num_threads: usize, f: impl FnOnce() -> T + Send) -> T {
    if num_threads > 0
        && let Ok(pool) = rayon::ThreadPoolBuilder::new()
            .num_threads(num_threads)
            .build()
    {
        return pool.install(f);
    }
    f()
}

/// Partition and sort `keys` with zero atomic contention and heavy-hitter sub-sharding.
#[must_use]
pub fn two_stage_radix_bin(keys: &[BucketSortKey], cfg: BinningConfig) -> ShardedBucketWorkspace {
    if keys.is_empty() {
        return ShardedBucketWorkspace {
            sorted_keys: Vec::new(),
            work_units: Vec::new(),
        };
    }
    run_in_thread_pool(cfg.num_threads, || two_stage_radix_bin_in_pool(keys, cfg))
}

fn two_stage_radix_bin_in_pool(
    keys: &[BucketSortKey],
    cfg: BinningConfig,
) -> ShardedBucketWorkspace {
    let num_buckets = 1usize << cfg.num_buckets_log2;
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
            |(wc_buf, fill), chunk| scatter_chunk_wc(chunk, cfg.num_buckets_log2, wc_buf, fill),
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
    let work_units = build_work_units(&global_starts, hh);
    let mut sorted_keys = vec![ZERO_KEY; keys.len()];
    let unit_slices = split_disjoint_units(&mut sorted_keys, &work_units);

    // Stage 2: Parallel L2-resident work-unit gather + sort (heavy sub-shards steal at unit granularity).
    let (heavy_units, light_units): (Vec<_>, Vec<_>) = work_units
        .iter()
        .copied()
        .zip(unit_slices)
        .partition(|(u, _)| {
            let b = u.primary_bucket as usize;
            global_starts[b + 1] - global_starts[b] > hh
        });
    let run_unit = |(u, dst): (BucketWorkUnit, &mut [BucketSortKey])| {
        gather_and_sort_work_unit(u, dst, &slabs, global_starts[u.primary_bucket as usize]);
    };
    rayon::join(
        || {
            heavy_units
                .into_par_iter()
                .with_max_len(1)
                .for_each(run_unit);
        },
        || light_units.into_par_iter().for_each(run_unit),
    );

    ShardedBucketWorkspace {
        sorted_keys,
        work_units,
    }
}

fn gather_and_sort_work_unit(
    unit: BucketWorkUnit,
    dst: &mut [BucketSortKey],
    slabs: &[ThreadSlab],
    mut slab_global_start: usize,
) {
    let b = unit.primary_bucket as usize;
    let mut cursor = 0usize;
    for slab in slabs {
        let cnt = slab.counts[b];
        if cnt > 0 {
            let slab_global_end = slab_global_start + cnt;
            let ov_start = unit.start.max(slab_global_start);
            let ov_end = unit.end.min(slab_global_end);
            if ov_start < ov_end {
                let len = ov_end - ov_start;
                let src_start = slab.offsets[b] + (ov_start - slab_global_start);
                dst[cursor..cursor + len].copy_from_slice(&slab.data[src_start..src_start + len]);
                cursor += len;
                if ov_end == unit.end {
                    break;
                }
            }
            slab_global_start = slab_global_end;
        }
    }
    if dst.len() > 1 {
        dst.sort_unstable_by_key(|k| (k.sort_key, k.frag_id));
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

fn split_disjoint_units<'a>(
    mut rest: &'a mut [BucketSortKey],
    units: &[BucketWorkUnit],
) -> Vec<&'a mut [BucketSortKey]> {
    let mut out = Vec::with_capacity(units.len());
    for u in units {
        let (head, tail) = rest.split_at_mut(u.end - u.start);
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
    run_in_thread_pool(cfg.num_threads, || {
        let num_buckets = 1usize << cfg.num_buckets_log2;
        let counts: Vec<AtomicUsize> = (0..num_buckets).map(|_| AtomicUsize::new(0)).collect();
        keys.par_iter().for_each(|k| {
            counts[k.primary_bucket(cfg.num_buckets_log2)].fetch_add(1, Ordering::Relaxed);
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
                let dst =
                    cursors[k.primary_bucket(cfg.num_buckets_log2)].fetch_add(1, Ordering::Relaxed);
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
    })
}
