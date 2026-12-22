//! Hardware micro-benchmark smoke suite (`H1`..`H4`).
//!
//! Evaluates PULSAR's four hardware-calibrated core pillars:
//! - `H1`: Lock-free two-stage write-combining radix binning under Zipfian RNA-seq skew.
//! - `H2`: Memory-level parallelism (`MLP`), `HugePage` backing, and coroutine prefetching.
//! - `H3`: Horizontal `AVX-512` abridged realignment cascade against scalar DP oracle.
//! - `H4`: Inline streaming zero-BAM `FRASER` Intron Jaccard and `Outrigger` tensor engine.

use std::path::Path;
use std::time::{Duration, Instant};

use pulsar_core::index::{ProbeQuery, PulsarHashBucket, PulsarHashIndexView, PulsarHashRecord};
use pulsar_core::seq::mix64;
use pulsar_io::hugepage::{HugePageBuffer, PageMode};
use rand::{Rng, RngCore, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use pulsar_core::fmath;

use crate::kernels::binning::{
    BinningConfig, BucketWorkUnit, atomic_cursor_bin_baseline, two_stage_radix_bin,
};
use crate::kernels::probe_simd::{
    probe_view_coroutined_count, probe_view_sync_count, sa_binary_search_baseline_count,
};
use crate::kernels::sort_key::BucketSortKey;
pub use crate::smoke_realign_splice::{
    run_h3_avx512_abridged_realign, run_h4_inline_fraser_jaccard,
};

/// Benchmark sizing scale for hardware micro-benchmarks.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum SmokeScale {
    /// Fast micro-scale for unit and integration testing (`< 50 ms`).
    Quick,
    /// Full hardware benchmark scale for Zen 5 performance validation.
    Full,
}

/// Report for Smoke Test 1: CCD-skew radix binning.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H1BinningReport {
    pub num_keys: usize,
    pub uniform_wc_mkeys_per_sec: f64,
    pub uniform_atomic_mkeys_per_sec: f64,
    pub zipf_wc_mkeys_per_sec: f64,
    pub zipf_atomic_mkeys_per_sec: f64,
    pub zipf_speedup_vs_atomic: f64,
    pub heavy_subshards_created: usize,
}

impl H1BinningReport {
    /// Formatted markdown summary for `H1` binning benchmark.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        format!(
            "### `H1` Binning: {} keys\n\
             - Uniform: {:.1}M (WC) vs {:.1}M (atomic)\n\
             - Zipf: {:.1}M (WC) vs {:.1}M (atomic) | Speedup: {:.2}x | Subshards: {}\n",
            self.num_keys,
            self.uniform_wc_mkeys_per_sec,
            self.uniform_atomic_mkeys_per_sec,
            self.zipf_wc_mkeys_per_sec,
            self.zipf_atomic_mkeys_per_sec,
            self.zipf_speedup_vs_atomic,
            self.heavy_subshards_created,
        )
    }
}

/// Report for Smoke Test 2: memory-level parallelism (`MLP`) and `HugePage` index traversal.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H2GraphMlpReport {
    pub table_bytes: usize,
    pub num_probes: usize,
    pub sa_bsearch_mprobes_per_sec: f64,
    pub sync_4k_mprobes_per_sec: f64,
    pub coro24_4k_mprobes_per_sec: f64,
    pub coro24_huge2m_mprobes_per_sec: f64,
    pub speedup_vs_sa_bsearch: f64,
    pub speedup_coro_vs_sync: f64,
    /// Queries whose key was planted in the table (half of `num_probes`).
    #[serde(default)]
    pub planted_hits: usize,
    /// Hits returned by the synchronous probe over all queries.
    #[serde(default)]
    pub observed_hits: usize,
    /// Planted queries that a probe misses.
    #[serde(default)]
    pub false_negative_count: usize,
    /// All probe kernels return `observed_hits`, and no planted query is missed.
    pub exact_hit_parity: bool,
}

impl H2GraphMlpReport {
    /// Formatted markdown summary for `H2` `MLP` and `HugePage` benchmark.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        format!(
            "### `H2` Graph `MLP`: {} B, {} probes\n\
             - SA: {:.1}M | Sync 4K: {:.1}M | Coro 4K: {:.1}M | Coro `HugePage` 2M: {:.1}M\n\
             - Speedup vs SA: {:.2}x | Coro vs Sync: {:.2}x | Exact Parity: {}\n\
             - Hits: {} for {} planted queries | Missed: {}\n",
            self.table_bytes,
            self.num_probes,
            self.sa_bsearch_mprobes_per_sec,
            self.sync_4k_mprobes_per_sec,
            self.coro24_4k_mprobes_per_sec,
            self.coro24_huge2m_mprobes_per_sec,
            self.speedup_vs_sa_bsearch,
            self.speedup_coro_vs_sync,
            self.exact_hit_parity,
            self.observed_hits,
            self.planted_hits,
            self.false_negative_count,
        )
    }
}

/// Report for Smoke Test 3: `AVX-512` abridged realignment cascade.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H3RealignReport {
    pub num_reads: usize,
    pub cascade_mreads_per_sec: f64,
    pub cascade_ns_per_read: f64,
    pub scalar_dp_mreads_per_sec: f64,
    pub scalar_dp_ns_per_read: f64,
    pub speedup_vs_scalar_dp: f64,
    pub tier0_fraction: f64,
    pub oracle_exact_matches: usize,
    pub oracle_checked: usize,
}

impl H3RealignReport {
    /// Formatted markdown summary for `H3` `AVX-512` realignment benchmark.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        format!(
            "### `H3` `AVX-512` Realign: {} reads\n\
             - Cascade: {:.1}M ({:.1} ns) | Scalar DP: {:.1}M ({:.1} ns) | Speedup: {:.2}x\n\
             - Tier-0: {:.1}% | DP Oracle Parity: {}/{}\n",
            self.num_reads,
            self.cascade_mreads_per_sec,
            self.cascade_ns_per_read,
            self.scalar_dp_mreads_per_sec,
            self.scalar_dp_ns_per_read,
            self.speedup_vs_scalar_dp,
            self.tier0_fraction * 100.0,
            self.oracle_exact_matches,
            self.oracle_checked,
        )
    }
}

/// Report for Smoke Test 4: inline `FRASER` Jaccard and `Outrigger` splice tensor engine.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H4SplicingReport {
    pub synthetic_fragments: usize,
    pub inline_mfrags_per_sec: f64,
    pub fraser_bams_verified: usize,
    pub fraser_bam_fragments: usize,
    pub oracle_split_exact_parity: bool,
    pub oracle_unsplit_exact_parity: bool,
    pub outrigger_se_count: usize,
    pub outrigger_mxe_count: usize,
}

impl H4SplicingReport {
    /// Formatted markdown summary for `H4` `FRASER` and `Outrigger` splicing benchmark.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        format!(
            "### `H4` Inline `FRASER` & `Outrigger`: {} frags ({:.1}M/s)\n\
             - BAMs: {} ({} frags) | Split: {} | Unsplit: {} | Events: {} SE, {} MXE\n",
            self.synthetic_fragments,
            self.inline_mfrags_per_sec,
            self.fraser_bams_verified,
            self.fraser_bam_fragments,
            self.oracle_split_exact_parity,
            self.oracle_unsplit_exact_parity,
            self.outrigger_se_count,
            self.outrigger_mxe_count,
        )
    }
}

/// Aggregated hardware smoke suite report covering `H1` through `H4`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmokeSuiteReport {
    pub h1: H1BinningReport,
    pub h2: H2GraphMlpReport,
    pub h3: H3RealignReport,
    pub h4: H4SplicingReport,
}

impl SmokeSuiteReport {
    /// Formatted markdown summary for the entire hardware smoke suite.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        format!(
            "## PULSAR Hardware Micro-Benchmark Smoke Suite\n\n{}\n{}\n{}\n{}",
            self.h1.markdown_summary(),
            self.h2.markdown_summary(),
            self.h3.markdown_summary(),
            self.h4.markdown_summary(),
        )
    }
}

fn ratio(num: f64, den: f64) -> f64 {
    if den > 0.0 { num / den } else { 0.0 }
}

#[expect(clippy::cast_precision_loss, reason = "throughput metrics fit in f64")]
pub(crate) fn throughput_mitems(n: usize, dur: Duration) -> f64 {
    (n as f64) / (dur.as_secs_f64().max(1e-9) * 1e6)
}

#[inline]
fn make_key(sort_key: u64, frag_id: usize) -> BucketSortKey {
    #[expect(clippy::cast_possible_truncation, reason = "frag_id fits in u32")]
    BucketSortKey {
        sort_key,
        frag_id: frag_id as u32,
        flags: 0,
        read_len_r1: 150,
        read_len_r2: 150,
    }
}

fn gen_uniform_keys(n: usize, seed: u64) -> Vec<BucketSortKey> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    (0..n).map(|i| make_key(rng.next_u64(), i)).collect()
}

fn gen_zipf_keys(n: usize, num_buckets_log2: u32, seed: u64) -> Vec<BucketSortKey> {
    let num_buckets = 1usize << num_buckets_log2;
    let mut cdf = Vec::with_capacity(num_buckets);
    let mut sum = 0.0f64;
    for i in 1..=num_buckets {
        #[expect(clippy::cast_precision_loss, reason = "bucket rank fits in f64")]
        let rank = i as f64;
        sum += fmath::powf(rank, -1.35);
        cdf.push(sum);
    }
    for c in &mut cdf {
        *c /= sum;
    }
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let shift = 64 - num_buckets_log2;
    let mask = (1u64 << shift) - 1;

    (0..n)
        .map(|i| {
            let u: f64 = rng.gen_range(0.0..1.0);
            let b = match cdf
                .binary_search_by(|v| v.partial_cmp(&u).unwrap_or(core::cmp::Ordering::Less))
            {
                Ok(idx) => idx,
                Err(idx) => idx.min(num_buckets.saturating_sub(1)),
            };
            make_key(((b as u64) << shift) | (rng.next_u64() & mask), i)
        })
        .collect()
}

fn count_heavy_subshards(
    keys: &[BucketSortKey],
    units: &[BucketWorkUnit],
    cfg: BinningConfig,
) -> usize {
    let mut counts = vec![0usize; 1usize << cfg.num_buckets_log2];
    for k in keys {
        counts[k.primary_bucket(cfg.num_buckets_log2)] += 1;
    }
    units
        .iter()
        .filter(|u| counts[u.primary_bucket as usize] > cfg.heavy_hitter_threshold)
        .count()
}

/// Run Smoke Test 1: CCD-skew radix binning (`H1`).
#[must_use]
pub fn run_h1_ccd_skew_binning(scale: SmokeScale) -> H1BinningReport {
    let (num_keys, hh) = match scale {
        SmokeScale::Quick => (8_192usize, 256usize),
        SmokeScale::Full => (4_000_000usize, 8_192usize),
    };
    let cfg = BinningConfig {
        num_buckets_log2: 12,
        heavy_hitter_threshold: hh,
    };
    let u_keys = gen_uniform_keys(num_keys, 0x5055_4C53_4152_0001);
    let z_keys = gen_zipf_keys(num_keys, cfg.num_buckets_log2, 0x5055_4C53_4152_0001 ^ 1);

    let t0 = Instant::now();
    let _ = two_stage_radix_bin(&u_keys, cfg);
    let u_wc_rate = throughput_mitems(num_keys, t0.elapsed());
    let t0 = Instant::now();
    let _ = atomic_cursor_bin_baseline(&u_keys, cfg);
    let u_at_rate = throughput_mitems(num_keys, t0.elapsed());
    let t0 = Instant::now();
    let z_ws = two_stage_radix_bin(&z_keys, cfg);
    let z_wc_rate = throughput_mitems(num_keys, t0.elapsed());
    let t0 = Instant::now();
    let _ = atomic_cursor_bin_baseline(&z_keys, cfg);
    let z_at_rate = throughput_mitems(num_keys, t0.elapsed());

    let heavy_subshards = count_heavy_subshards(&z_keys, &z_ws.work_units, cfg);
    let speedup = if z_at_rate > 0.0 {
        z_wc_rate / z_at_rate
    } else {
        0.0
    };

    H1BinningReport {
        num_keys,
        uniform_wc_mkeys_per_sec: u_wc_rate,
        uniform_atomic_mkeys_per_sec: u_at_rate,
        zipf_wc_mkeys_per_sec: z_wc_rate,
        zipf_atomic_mkeys_per_sec: z_at_rate,
        zipf_speedup_vs_atomic: speedup,
        heavy_subshards_created: heavy_subshards,
    }
}

/// Slots `0..PLANTED_SLOTS` of every synthetic bucket hold a seed.
const PLANTED_SLOTS: u64 = 4;

/// Hash word of the seed planted in `slot` of bucket `b_idx`: the one key function of the `H2`
/// table and its queries.
const fn planted_seed(b_idx: u64, slot: u64) -> u64 {
    mix64(((b_idx << 3) | slot) ^ 0xA5A5_5A5A)
}

/// `(tag25, strobe2)` of a [`planted_seed`].
const fn planted_tag(h: u64) -> (u64, u8) {
    (h & 0x01FF_FFFF, ((h >> 25) & 31) as u8)
}

fn fill_synthetic_buckets(buf: &mut [PulsarHashBucket]) {
    buf.par_chunks_mut(16_384)
        .enumerate()
        .for_each(|(chunk_id, chunk)| {
            let base = chunk_id * 16_384;
            for (off, bucket) in chunk.iter_mut().enumerate() {
                let b_idx = (base + off) as u64;
                let mut recs = [PulsarHashRecord::EMPTY; 8];
                for (slot, rec) in (0..PLANTED_SLOTS).zip(&mut recs) {
                    let h = planted_seed(b_idx, slot);
                    let (tag25, strobe2) = planted_tag(h);
                    #[expect(clippy::cast_possible_truncation, reason = "masked to 28 bits")]
                    let coord = (h as u32) & 0x0FFF_FFFF;
                    *rec = PulsarHashRecord::new_hit(tag25, strobe2, ((h >> 30) & 1) != 0, coord);
                }
                bucket.records = recs;
            }
        });
}

/// Even queries look up a planted seed, odd ones a random tag.
fn gen_h2_queries(num_pri: usize, num_probes: usize, seed: u64) -> (Vec<ProbeQuery>, Vec<u64>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mask = num_pri - 1;
    let mut queries = Vec::with_capacity(num_probes);
    for i in 0..num_probes {
        let b_idx = usize::try_from(rng.next_u64() & (mask as u64)).unwrap_or(0);
        let (tag25, strobe2) = if (i & 1) == 0 {
            planted_tag(planted_seed(b_idx as u64, (i as u64 >> 1) % PLANTED_SLOTS))
        } else {
            (
                rng.next_u64() & 0x01FF_FFFF,
                u8::try_from(rng.next_u32() & 31).unwrap_or(0),
            )
        };
        let qhash = ((b_idx as u64) << 34) | (tag25 << 9);
        queries.push(ProbeQuery::new(qhash, strobe2));
    }
    let mut sa_keys: Vec<u64> = Vec::with_capacity(num_pri);
    (0..num_pri)
        .into_par_iter()
        .map(|i| mix64(i as u64))
        .collect_into_vec(&mut sa_keys);
    sa_keys.par_sort_unstable();
    (queries, sa_keys)
}

/// `(planted queries, planted queries without a hit)` of [`gen_h2_queries`] output (untimed).
fn count_planted_misses(view: PulsarHashIndexView<'_>, queries: &[ProbeQuery]) -> (usize, usize) {
    let planted = queries.iter().step_by(2);
    let missed = planted
        .clone()
        .filter(|q| probe_view_sync_count(view, core::slice::from_ref(*q)) == 0);
    (planted.len(), missed.count())
}

fn alloc_filled_buckets(
    num_pri: usize,
    mode: PageMode,
) -> Option<HugePageBuffer<PulsarHashBucket>> {
    let mut buf = HugePageBuffer::<PulsarHashBucket>::new_zeroed(num_pri, mode).ok()?;
    fill_synthetic_buckets(buf.as_mut_slice());
    Some(buf)
}

/// Run Smoke Test 2: memory-level parallelism (`MLP`) and `HugePage` index traversal (`H2`).
#[must_use]
pub fn run_h2_mlp_graph_traversal(scale: SmokeScale) -> H2GraphMlpReport {
    let (bits, num_probes) = match scale {
        SmokeScale::Quick => (13u32, 4_096usize),
        SmokeScale::Full => (24u32, 1_000_000usize),
    };
    let num_primary = 1usize << bits;
    let table_bytes = num_primary * size_of::<PulsarHashBucket>();
    let (queries, sa_keys) = gen_h2_queries(num_primary, num_probes, 0x5055_4C53_4152_0002);
    let q_hashes: Vec<u64> = queries.iter().map(|q| q.hash).collect();

    let t0 = Instant::now();
    let _ = sa_binary_search_baseline_count(&sa_keys, &q_hashes);
    let sa_rate = throughput_mitems(num_probes, t0.elapsed());

    let buf_4k = alloc_filled_buckets(num_primary, PageMode::Standard4K);
    let mut fallback = Vec::new();
    if buf_4k.is_none() {
        fallback = vec![PulsarHashBucket::EMPTY; num_primary];
        fill_synthetic_buckets(&mut fallback);
    }
    let buf_huge = alloc_filled_buckets(num_primary, PageMode::TransparentHuge2M);
    let empty_ov: [PulsarHashBucket; 0] = [];
    let view_4k = PulsarHashIndexView {
        primary: buf_4k.as_ref().map_or(&fallback[..], |b| b.as_slice()),
        overflow: &empty_ov,
    };
    let view_huge = PulsarHashIndexView {
        primary: buf_huge.as_ref().map_or(view_4k.primary, |b| b.as_slice()),
        overflow: &empty_ov,
    };

    let warm = &queries[..queries.len().min(4_096)];
    let _ = probe_view_coroutined_count::<24>(view_4k, warm)
        ^ probe_view_coroutined_count::<24>(view_huge, warm);

    let t0 = Instant::now();
    let sync_hits = probe_view_sync_count(view_4k, &queries);
    let sync_rate = throughput_mitems(num_probes, t0.elapsed());
    let t0 = Instant::now();
    let coro_4k_hits = probe_view_coroutined_count::<24>(view_4k, &queries);
    let coro_4k_rate = throughput_mitems(num_probes, t0.elapsed());
    let t0 = Instant::now();
    let coro_huge_hits = probe_view_coroutined_count::<24>(view_huge, &queries);
    let coro_huge_rate = throughput_mitems(num_probes, t0.elapsed());

    let (planted_hits, missed_4k) = count_planted_misses(view_4k, &queries);
    let false_negative_count = missed_4k.max(count_planted_misses(view_huge, &queries).1);
    let exact_hit_parity =
        sync_hits == coro_4k_hits && coro_4k_hits == coro_huge_hits && false_negative_count == 0;
    let best_coro = coro_huge_rate.max(coro_4k_rate);
    let speedup_vs_sa = ratio(best_coro, sa_rate);
    let speedup_coro_vs_sync = ratio(best_coro, sync_rate);

    H2GraphMlpReport {
        table_bytes,
        num_probes,
        sa_bsearch_mprobes_per_sec: sa_rate,
        sync_4k_mprobes_per_sec: sync_rate,
        coro24_4k_mprobes_per_sec: coro_4k_rate,
        coro24_huge2m_mprobes_per_sec: coro_huge_rate,
        speedup_vs_sa_bsearch: speedup_vs_sa,
        speedup_coro_vs_sync,
        planted_hits,
        observed_hits: sync_hits,
        false_negative_count,
        exact_hit_parity,
    }
}

/// Execute all four hardware micro-benchmark smoke tests (`H1`..`H4`).
#[must_use]
pub fn run_all_hardware_smokes(scale: SmokeScale, repo_root: &Path) -> SmokeSuiteReport {
    SmokeSuiteReport {
        h1: run_h1_ccd_skew_binning(scale),
        h2: run_h2_mlp_graph_traversal(scale),
        h3: run_h3_avx512_abridged_realign(scale),
        h4: run_h4_inline_fraser_jaccard(scale, repo_root),
    }
}
