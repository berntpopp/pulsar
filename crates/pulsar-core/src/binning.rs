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
    run_in_thread_pool(cfg.num_threads, || {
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
    })
}

pub(crate) const EXTRA_INDEL_TAG: u16 = 0x4944;

impl crate::aligner::MateAlignment {
    /// Record a second inline indel (`r_pos`, `delta`) in the spare tail slot of `spans`.
    #[inline]
    pub const fn set_extra_indel(&mut self, r_pos: u16, delta: i8) {
        use crate::aligner::MAX_MATE_SPANS;
        if delta != 0 && (self.span_cnt as usize) < MAX_MATE_SPANS {
            let tail = self.spans[MAX_MATE_SPANS - 1];
            let hi16 = if tail.matched_bases == EXTRA_INDEL_TAG {
                tail.start & 0xFFFF_0000
            } else {
                0
            };
            self.spans[MAX_MATE_SPANS - 1] = crate::splicing::AlignedSpan::new(
                hi16 | (r_pos as u32),
                delta.cast_unsigned() as u32,
                EXTRA_INDEL_TAG,
            );
        }
    }

    /// Return up to two inline indels `(r_pos_u16, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "u16/u8 bitfield unpacking")]
    pub const fn indels_u16(&self) -> ([(u16, i8); 2], usize) {
        use crate::aligner::MAX_MATE_SPANS;
        if self.indel_delta == 0 {
            return ([(0, 0); 2], 0);
        }
        let tail = self.spans[MAX_MATE_SPANS - 1];
        let has_tag =
            (self.span_cnt as usize) < MAX_MATE_SPANS && tail.matched_bases == EXTRA_INDEL_TAG;
        let r1 = if self.indel_r_pos == u8::MAX && has_tag && (tail.start >> 16) != 0 {
            (tail.start >> 16) as u16
        } else {
            self.indel_r_pos as u16
        };
        let first = (r1, self.indel_delta);
        if has_tag {
            let second = ((tail.start & 0xFFFF) as u16, (tail.end as u8).cast_signed());
            if second.1 != 0 {
                return if first.0 <= second.0 {
                    ([first, second], 2)
                } else {
                    ([second, first], 2)
                };
            }
        }
        ([first, (0, 0)], 1)
    }

    /// Return up to two inline indels `(r_pos, delta)` sorted by ascending read offset `r_pos`.
    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "saturated <= 255")]
    pub const fn indels(&self) -> ([(u8, i8); 2], usize) {
        let (arr, n) = self.indels_u16();
        let r0 = if arr[0].0 > 255 { 255 } else { arr[0].0 as u8 };
        let r1 = if arr[1].0 > 255 { 255 } else { arr[1].0 as u8 };
        ([(r0, arr[0].1), (r1, arr[1].1)], n)
    }

    /// Base substitution edits excluding inline indel bases (`core_edits - total_indel_bp`).
    #[inline]
    #[must_use]
    pub const fn sub_edits(&self) -> u8 {
        let (arr, _) = self.indels_u16();
        let indel_bp = arr[0]
            .1
            .unsigned_abs()
            .saturating_add(arr[1].1.unsigned_abs());
        self.core_edits.saturating_sub(indel_bp)
    }
}

impl crate::realign::SplicedLocusTemplate {
    #[inline]
    pub(crate) fn has_snp_in(&self, start: usize, len: usize) -> bool {
        let mask = (1u64 << len) - 1;
        let dl = Self::extract_u64(&self.ref_lo, start) ^ Self::extract_u64(&self.alt_lo, start);
        let dh = Self::extract_u64(&self.ref_hi, start) ^ Self::extract_u64(&self.alt_hi, start);
        ((dl | dh) & mask) != 0
    }

    pub(crate) fn decode_chunk(
        &self,
        start: usize,
        len: usize,
        use_alt: bool,
    ) -> crate::seq::PackedRead2Bit {
        let (pl, ph) = if use_alt {
            (&self.alt_lo, &self.alt_hi)
        } else {
            (&self.ref_lo, &self.ref_hi)
        };
        let (mut seq_lo, mut seq_hi, mut hq_mask, mut n_mask) = ([0; 3], [0; 3], [0; 3], [0; 3]);
        for w in 0..len.div_ceil(64) {
            let valid = (len - w * 64).min(64);
            let (off, mask) = (start + w * 64, u64::MAX >> (64 - valid));
            (seq_lo[w], seq_hi[w]) = (
                Self::extract_u64(pl, off) & mask,
                Self::extract_u64(ph, off) & mask,
            );
            hq_mask[w] = Self::extract_u64(&self.valid_mask, off) & mask;
            n_mask[w] = (!hq_mask[w]) & mask;
        }
        #[expect(clippy::cast_possible_truncation, reason = "len <= 192 fits in u8")]
        crate::seq::PackedRead2Bit {
            seq_lo,
            seq_hi,
            hq_mask,
            n_mask,
            len: len as u8,
        }
    }
}

pub(crate) fn compute_template_diff_words(
    tpl: &crate::realign::SplicedLocusTemplate,
    read: &crate::seq::PackedRead2Bit,
    diag: i32,
) -> ([u64; 3], [u64; 3]) {
    use crate::realign::SplicedLocusTemplate;
    let (m, tpl_len) = (usize::from(read.len), tpl.valid_len());
    let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let base_i = w * 64;
        let valid = m.saturating_sub(base_i).min(64);
        if valid == 0 {
            break;
        }
        let valid_mask = if valid >= 64 {
            u64::MAX
        } else {
            (1u64 << valid) - 1
        };
        let t_w = diag + i32::try_from(base_i).unwrap_or(0);
        if let Ok(tu) = usize::try_from(t_w)
            && tu + valid <= tpl_len
        {
            let rl = SplicedLocusTemplate::extract_u64(&tpl.ref_lo, tu);
            let rh = SplicedLocusTemplate::extract_u64(&tpl.ref_hi, tu);
            let al = SplicedLocusTemplate::extract_u64(&tpl.alt_lo, tu);
            let ah = SplicedLocusTemplate::extract_u64(&tpl.alt_hi, tu);
            let tv = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, tu);
            let valid_both = (!read.n_mask[w]) & tv & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) = boundary_template_word(tpl, read, w, valid, t_w);
        }
    }
    (err_words, alt_words)
}

fn boundary_template_word(
    tpl: &crate::realign::SplicedLocusTemplate,
    read: &crate::seq::PackedRead2Bit,
    w: usize,
    valid: usize,
    t_w: i32,
) -> (u64, u64) {
    let (mut ew, mut aw) = (0u64, 0u64);
    let tpl_len_i = i32::try_from(tpl.valid_len()).unwrap_or(0);
    for b in 0..valid {
        let ti = t_w + i32::try_from(b).unwrap_or(0);
        let q_valid = ((read.n_mask[w] >> b) & 1) == 0;
        let Ok(tu) = usize::try_from(ti) else {
            ew |= 1u64 << b;
            continue;
        };
        if !q_valid || ti >= tpl_len_i || ((tpl.valid_mask[tu >> 6] >> (tu & 63)) & 1) == 0 {
            ew |= 1u64 << b;
            continue;
        }
        let (ql, qh) = ((read.seq_lo[w] >> b) & 1, (read.seq_hi[w] >> b) & 1);
        let r_eq = (((tpl.ref_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.ref_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        let a_eq = (((tpl.alt_lo[tu >> 6] >> (tu & 63)) & 1) == ql)
            && (((tpl.alt_hi[tu >> 6] >> (tu & 63)) & 1) == qh);
        ew |= u64::from(!r_eq && !a_eq) << b;
        aw |= u64::from(!r_eq && a_eq) << b;
    }
    (ew, aw)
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
            num_threads: 2,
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
}
