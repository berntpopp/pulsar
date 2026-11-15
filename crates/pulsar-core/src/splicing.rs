//! Inline zero-BAM Intron-Jaccard Beta-Binomial Screen and `Outrigger` splice tensor engine.
//!
//! Accumulates deduplicated fragment-level split counts `n_{d,a}` (plus phased `H1`/`H2`
//! ASE counts) alongside sparse 64-Kbp tiled Anchor-Eroded 1D `unsplit_delta` slabs,
//! recovering exact retroactive `(u_d, u_a)` unspliced boundary counts in `O(1)` for
//! both annotated and end-of-stream novel cryptic junctions without writing a BAM.

use rayon::prelude::*;
use rustc_hash::{FxBuildHasher, FxHashMap};
use serde::{Deserialize, Serialize};

use crate::splicing_cohort::screen_cohort_rows;
pub use crate::splicing_cohort::{
    drop_unsplit_junctions, intron_jaccard_denom, recompute_cohort_beta_binomial,
};
pub use crate::splicing_events::{
    MutuallyExclusiveExonEvent, OutriggerEventSummary, SkippedExonEvent, extract_outrigger_se_mxe,
    logistic, logit_clamped, power_iter_svd_vec, solve_ridge_qxq,
};
pub use crate::stats::{benjamini_hochberg_fdr, exact_beta_binomial_two_sided_p, ln_gamma};

#[cfg(test)]
mod reduce_tests;

/// Default `FRASER 2.0` Intron Jaccard continuity pseudocount (`c = 0.1`).
pub const DEFAULT_JACCARD_PSEUDOCOUNT: f64 = 0.1;

/// Sparse `unsplit_delta` tile width (`64` bp = `256 B`): small tiles keep sparsely covered loci
/// cheap (`1,024` bp tiles cost `+1.1 GB` peak at 10M pairs); `unsplit_at` is exact for any width.
const TILE_SHIFT: u32 = 6;
const TILE_LEN: usize = 1 << TILE_SHIFT;
const TILE_MASK: u32 = (1 << TILE_SHIFT) - 1;

const MAX_DONOR_POS: u32 = (1 << 28) - 1;
const MAX_INTRON_LEN: u32 = (1 << 26) - 1;

/// Canonical splice-motif strand tag (`2` bits in [`PackedJunctionKey`]).
#[repr(u8)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SpliceStrand {
    /// Unstranded or ambiguous motif (`*`).
    Unknown = 0,
    /// Forward strand (`+`, e.g. `GT-AG` / `GC-AG`).
    Forward = 1,
    /// Reverse strand (`-`, e.g. `CT-AC` / `CT-GC`).
    Reverse = 2,
    /// Non-canonical splice dinucleotide.
    NonCanonical = 3,
}

impl SpliceStrand {
    #[inline]
    #[must_use]
    pub const fn from_bits(bits: u64) -> Self {
        match bits & 0b11 {
            1 => Self::Forward,
            2 => Self::Reverse,
            3 => Self::NonCanonical,
            _ => Self::Unknown,
        }
    }
}

/// Classify a 4-base intron motif `(d0, d1, a0, a1)` into its [`SpliceStrand`] and canonical U2/U12 status.
#[inline]
#[must_use]
pub(crate) const fn classify_intron_motif(d0: u8, d1: u8, a0: u8, a1: u8) -> (SpliceStrand, bool) {
    match (d0 | 0x20, d1 | 0x20, a0 | 0x20, a1 | 0x20) {
        (b'g', b't' | b'c', b'a', b'g') | (b'a', b't', b'a', b'c') => (SpliceStrand::Forward, true),
        (b'c', b't', b'a' | b'g', b'c') | (b'g', b't', b'a', b't') => (SpliceStrand::Reverse, true),
        _ => (SpliceStrand::Unknown, false),
    }
}

/// Single-end donor candidate check (`GT`, `GC`, or reverse-strand `CT`; paired `AT-AC` is checked in [`classify_intron_motif`]).
// shortcut: single-end candidate scan excludes AT to avoid intronic AT noise; exact-center AT-AC still passes classify_intron_motif.
#[inline]
#[must_use]
pub(crate) const fn is_donor_dinuc(d0: u8, d1: u8) -> bool {
    matches!((d0 | 0x20, d1 | 0x20), (b'g', b't' | b'c') | (b'c', b't'))
}

/// Single-end acceptor candidate check (`AG`, `AC`, or reverse-strand `GC`; paired `GT-AT` is checked in [`classify_intron_motif`]).
#[inline]
#[must_use]
pub(crate) const fn is_acceptor_dinuc(a0: u8, a1: u8) -> bool {
    matches!((a0 | 0x20, a1 | 0x20), (b'a', b'g' | b'c') | (b'g', b'c'))
}

/// Haplotype assignment tag from dual-bitplane VCF realignment (`ASE` tracking).
#[repr(u8)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum HaplotypeTag {
    /// No informative heterozygous VCF site overlapped the fragment.
    Unknown = 0,
    /// Haplotype `H1` of the phased VCF (SAM `HP:i:1`).
    AltH1 = 1,
    /// Haplotype `H2` of the phased VCF (SAM `HP:i:2`).
    RefH2 = 2,
}

/// 64-bit register-packed splice-junction key:
/// `[63:56] chrom_id (8b) | [55:28] donor_0b (28b) | [27:2] intron_len (26b) | [1:0] strand (2b)`.
#[repr(transparent)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct PackedJunctionKey(pub u64);

impl PackedJunctionKey {
    /// Pack a 0-based half-open intron `[donor_pos, acceptor_pos)` on `chrom_id`.
    ///
    /// # Examples
    /// ```
    /// use pulsar_core::splicing::{PackedJunctionKey, SpliceStrand};
    /// let key = PackedJunctionKey::new(1, 10_000, 12_500, SpliceStrand::Forward).unwrap();
    /// assert_eq!((key.chrom_id(), key.donor_pos(), key.acceptor_pos()), (1, 10_000, 12_500));
    /// assert_eq!(key.strand(), SpliceStrand::Forward);
    /// ```
    #[inline]
    #[must_use]
    pub const fn new(
        chrom_id: u8,
        donor_pos: u32,
        acceptor_pos: u32,
        strand: SpliceStrand,
    ) -> Option<Self> {
        if acceptor_pos <= donor_pos || donor_pos > MAX_DONOR_POS {
            return None;
        }
        let intron_len = acceptor_pos - donor_pos;
        if intron_len > MAX_INTRON_LEN {
            return None;
        }
        let raw = ((chrom_id as u64) << 56)
            | ((donor_pos as u64) << 28)
            | ((intron_len as u64) << 2)
            | (strand as u64);
        Some(Self(raw))
    }

    #[inline]
    #[must_use]
    pub const fn chrom_id(self) -> u8 {
        (self.0 >> 56) as u8
    }

    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "masked to 28 bits")]
    pub const fn donor_pos(self) -> u32 {
        ((self.0 >> 28) & (MAX_DONOR_POS as u64)) as u32
    }

    #[inline]
    #[must_use]
    #[expect(clippy::cast_possible_truncation, reason = "masked to 26 bits")]
    pub const fn intron_len(self) -> u32 {
        ((self.0 >> 2) & (MAX_INTRON_LEN as u64)) as u32
    }

    #[inline]
    #[must_use]
    pub const fn acceptor_pos(self) -> u32 {
        self.donor_pos() + self.intron_len()
    }

    #[inline]
    #[must_use]
    pub const fn strand(self) -> SpliceStrand {
        SpliceStrand::from_bits(self.0)
    }
}

/// Accumulated fragment-level counts for a single [`PackedJunctionKey`].
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionAcc {
    /// Deduplicated fragment split count (`n_{d,a}`).
    pub split: u32,
    /// Fragments phased to `ALT` (`H1`).
    pub h1_alt: u32,
    /// Fragments phased to `REF` (`H2`).
    pub h2_ref: u32,
}

/// Contiguous exonic alignment block `[start, end)` (0-based half-open; small `<= 2 bp` indels bridged).
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct AlignedSpan {
    pub start: u32,
    pub end: u32,
    pub matched_bases: u16,
}

impl AlignedSpan {
    #[inline]
    #[must_use]
    pub const fn new(start: u32, end: u32, matched_bases: u16) -> Self {
        Self {
            start,
            end,
            matched_bases,
        }
    }
}

/// Single-mate candidate intron `[donor_pos, acceptor_pos)` with per-mate exonic overhangs.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct CandidateJunction {
    pub donor_pos: u32,
    pub acceptor_pos: u32,
    pub left_anchor: u16,
    pub right_anchor: u16,
    pub strand: SpliceStrand,
}

impl CandidateJunction {
    #[inline]
    #[must_use]
    pub const fn new(
        donor_pos: u32,
        acceptor_pos: u32,
        left_anchor: u16,
        right_anchor: u16,
        strand: SpliceStrand,
    ) -> Self {
        Self {
            donor_pos,
            acceptor_pos,
            left_anchor,
            right_anchor,
            strand,
        }
    }
}

/// Paired-end (or single-end) fragment alignment observation fed inline to a thread shard.
#[derive(Debug, Clone)]
pub struct FragmentObservation {
    pub chrom_id: u8,
    pub haplotype: HaplotypeTag,
    pub spans: Vec<AlignedSpan>,
    pub junctions: Vec<CandidateJunction>,
}

/// Anchor-erosion parameters matching `FRASER 2.0` (`minAnchor = 5`).
#[derive(Debug, Copy, Clone, Serialize, Deserialize)]
pub struct SpliceTensorConfig {
    /// Minimum required overhang bases on *both* sides of a splice site (`default = 5`).
    pub min_anchor: u16,
}

impl Default for SpliceTensorConfig {
    fn default() -> Self {
        Self { min_anchor: 5 }
    }
}

/// Thread-local lock-free splicing accumulator shard (zero atomics in alignment hot loop).
#[derive(Debug)]
pub struct SpliceTensorShard {
    cfg: SpliceTensorConfig,
    junctions: FxHashMap<PackedJunctionKey, JunctionAcc>,
    delta_tiles: FxHashMap<(u8, u32), Vec<i32>>,
}

impl SpliceTensorShard {
    #[must_use]
    pub fn new(cfg: SpliceTensorConfig) -> Self {
        Self {
            cfg,
            junctions: FxHashMap::default(),
            delta_tiles: FxHashMap::default(),
        }
    }

    /// Observe one fragment: validate per-mate overhangs, deduplicate across `R1`/`R2`,
    /// erode exonic spans by `min_anchor`, union overlapping intervals, and update `delta`.
    pub fn observe_fragment(&mut self, frag: &FragmentObservation) {
        self.observe_raw(frag.chrom_id, frag.haplotype, &frag.spans, &frag.junctions);
    }

    /// Zero-allocation slice observer identical to [`Self::observe_fragment`].
    pub fn observe_raw(
        &mut self,
        chrom_id: u8,
        haplotype: HaplotypeTag,
        spans: &[AlignedSpan],
        junctions: &[CandidateJunction],
    ) {
        let m_u16 = self.cfg.min_anchor;
        let m_u32 = u32::from(m_u16);

        // 1. Validate per-mate overhangs BEFORE fragment-level deduplication.
        let mut seen_keys = [PackedJunctionKey(0); 16];
        let mut n_seen = 0usize;
        for cand in junctions {
            if cand.left_anchor < m_u16 || cand.right_anchor < m_u16 {
                continue;
            }
            let Some(key) =
                PackedJunctionKey::new(chrom_id, cand.donor_pos, cand.acceptor_pos, cand.strand)
            else {
                continue;
            };
            if !seen_keys[..n_seen].contains(&key) {
                self.record_junction_hit(key, haplotype, 1);
                if n_seen < seen_keys.len() {
                    seen_keys[n_seen] = key;
                    n_seen += 1;
                }
            }
        }

        // 2. Erode each exonic block `[s, e)` to `[s + m, e - m + 1)`, union across R1/R2, update 1D delta.
        let erode = |sp: &AlignedSpan| -> Option<(u32, u32)> {
            (sp.end > sp.start && (sp.end - sp.start) >= 2 * m_u32 && sp.matched_bases >= 2 * m_u16)
                .then(|| (sp.start + m_u32, sp.end + 1 - m_u32))
                .filter(|&(lo, hi)| lo < hi)
        };
        if spans.len() <= 16 {
            let mut eroded = [(0u32, 0u32); 16];
            let mut n_eroded = 0usize;
            for iv in spans.iter().filter_map(erode) {
                eroded[n_eroded] = iv;
                n_eroded += 1;
            }
            self.apply_merged_eroded_intervals(chrom_id, &mut eroded[..n_eroded]);
        } else {
            let mut eroded: Vec<(u32, u32)> = spans.iter().filter_map(erode).collect();
            self.apply_merged_eroded_intervals(chrom_id, &mut eroded);
        }
    }

    /// Directly accumulate a pre-counted split junction (used for cohort merging / fixtures).
    pub fn add_direct_junction_count(&mut self, key: PackedJunctionKey, count: u32) {
        if count > 0 {
            self.record_junction_hit(key, HaplotypeTag::Unknown, count);
        }
    }

    /// Directly accumulate an unspliced boundary count at 0-based `boundary_pos`.
    pub fn add_direct_unsplit_site_count(&mut self, chrom_id: u8, boundary_pos: u32, count: u32) {
        if count == 0 {
            return;
        }
        #[expect(clippy::cast_possible_wrap, reason = "site counts fit in i32")]
        let delta = count as i32;
        self.add_delta(chrom_id, boundary_pos, delta);
        self.add_delta(chrom_id, boundary_pos.saturating_add(1), -delta);
    }

    #[inline]
    fn record_junction_hit(&mut self, key: PackedJunctionKey, hap: HaplotypeTag, inc: u32) {
        let entry = self.junctions.entry(key).or_default();
        entry.split += inc;
        match hap {
            HaplotypeTag::AltH1 => entry.h1_alt += inc,
            HaplotypeTag::RefH2 => entry.h2_ref += inc,
            HaplotypeTag::Unknown => {}
        }
    }

    fn apply_merged_eroded_intervals(&mut self, chrom_id: u8, eroded: &mut [(u32, u32)]) {
        if eroded.is_empty() {
            return;
        }
        if eroded.len() > 1 {
            eroded.sort_unstable_by_key(|&(lo, _)| lo);
        }
        let (mut cur_lo, mut cur_hi) = eroded[0];
        for &(lo, hi) in &eroded[1..] {
            if lo <= cur_hi {
                cur_hi = cur_hi.max(hi);
            } else {
                self.record_eroded_span(chrom_id, cur_lo, cur_hi);
                cur_lo = lo;
                cur_hi = hi;
            }
        }
        self.record_eroded_span(chrom_id, cur_lo, cur_hi);
    }

    #[inline]
    fn record_eroded_span(&mut self, chrom_id: u8, lo: u32, hi: u32) {
        self.add_delta(chrom_id, lo, 1);
        for t_mid in ((lo >> TILE_SHIFT) + 1)..(hi >> TILE_SHIFT) {
            self.delta_tiles
                .entry((chrom_id, t_mid))
                .or_insert_with(|| vec![0i32; TILE_LEN]);
        }
        self.add_delta(chrom_id, hi, -1);
    }

    #[inline]
    fn add_delta(&mut self, chrom_id: u8, pos: u32, val: i32) {
        let tile = self
            .delta_tiles
            .entry((chrom_id, pos >> TILE_SHIFT))
            .or_insert_with(|| vec![0i32; TILE_LEN]);
        tile[(pos & TILE_MASK) as usize] += val;
    }

    /// Merge all of `other` into `self`, moving tiles whose key `self` lacks.
    fn merge_from(&mut self, mut other: Self) {
        for (tk, src) in other.delta_tiles.drain() {
            match self.delta_tiles.get_mut(&tk) {
                Some(dst) => dst.iter_mut().zip(src).for_each(|(d, s)| *d += s),
                None => drop(self.delta_tiles.insert(tk, src)),
            }
        }
        self.merge_part_from(&other, 0, 1); // junctions only: `other`'s tiles are drained
    }

    /// Merge the keys of `other` with `key % parts == part` into `self` (`(0, 1)` merges all), so
    /// disjoint partitions of thread-local shards merge in parallel.
    pub(crate) fn merge_part_from(&mut self, other: &Self, part: u64, parts: u64) {
        for (&k, &acc) in other.junctions.iter().filter(|(k, _)| k.0 % parts == part) {
            let dst = self.junctions.entry(k).or_default();
            dst.split += acc.split;
            dst.h1_alt += acc.h1_alt;
            dst.h2_ref += acc.h2_ref;
        }
        let tiles = other.delta_tiles.iter();
        for (&tk, src_tile) in tiles.filter(|(tk, _)| u64::from(tk.1) % parts == part) {
            let dst_tile = self
                .delta_tiles
                .entry(tk)
                .or_insert_with(|| vec![0i32; TILE_LEN]);
            for (d, &s) in dst_tile.iter_mut().zip(src_tile) {
                *d += s;
            }
        }
    }
}

/// Reduced genome-wide splice tensor with `O(1)` prefix-summed unspliced coverage tiles.
#[derive(Debug, Default)]
pub struct ReducedSpliceTensor {
    pub junctions: FxHashMap<PackedJunctionKey, JunctionAcc>,
    cov_tiles: FxHashMap<(u8, u32), Vec<u32>>,
}

impl ReducedSpliceTensor {
    /// Query retroactive unspliced fragment coverage (`u_d` or `u_a`) at 0-based `boundary_pos` in `O(1)`.
    #[inline]
    #[must_use]
    pub fn unsplit_at(&self, chrom_id: u8, boundary_pos: u32) -> u32 {
        self.cov_tiles
            .get(&(chrom_id, boundary_pos >> TILE_SHIFT))
            .map_or(0, |t| t[(boundary_pos & TILE_MASK) as usize])
    }
}

/// Reduce thread-local [`SpliceTensorShard`]s into a prefix-summed [`ReducedSpliceTensor`],
/// consuming them: tiles are moved (and prefix-summed in place), never copied, so key-disjoint
/// shards peak at one copy of the tensor.
#[must_use]
pub fn reduce_splice_shards(
    shards: impl IntoIterator<Item = SpliceTensorShard>,
) -> ReducedSpliceTensor {
    let mut shards = shards.into_iter();
    let mut acc = shards
        .next()
        .unwrap_or_else(|| SpliceTensorShard::new(SpliceTensorConfig::default()));
    for sh in shards {
        acc.merge_from(sh);
    }
    let mut junctions = acc.junctions;
    // STAR-like stricter support: novel REF-non-canonical junctions need >= 3 unique split reads.
    junctions.retain(|k, a| k.strand() != SpliceStrand::NonCanonical || a.split >= 3);
    let mut tiles: Vec<((u8, u32), Vec<i32>)> = acc.delta_tiles.into_iter().collect();
    tiles.sort_unstable_by_key(|&(tk, _)| tk);
    let mut cov_tiles = FxHashMap::with_capacity_and_hasher(tiles.len(), FxBuildHasher);
    let (mut cur_chrom, mut running) = (u8::MAX, 0i64);
    for (tk, d_tile) in tiles {
        if tk.0 != cur_chrom {
            (cur_chrom, running) = (tk.0, 0);
        }
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "coverage prefix sum is non-negative and <= u32::MAX"
        )]
        let to_cov = |dv: i32| {
            running += i64::from(dv);
            running.max(0) as u32
        };
        // Same-layout `i32 -> u32` map-collect reuses the tile's allocation in place.
        cov_tiles.insert(tk, d_tile.into_iter().map(to_cov).collect());
    }
    ReducedSpliceTensor {
        junctions,
        cov_tiles,
    }
}

/// Per-intron `FRASER 2.0` Intron Jaccard Index output record.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2JaccardRow {
    pub key: PackedJunctionKey,
    pub split_count: u32,
    pub h1_alt_count: u32,
    pub h2_ref_count: u32,
    pub donor_split_sum: u32,
    pub acceptor_split_sum: u32,
    pub unsplit_donor: u32,
    pub unsplit_acceptor: u32,
    pub jaccard: f64,
}

type SiteSplitSums = (FxHashMap<(u8, u32), u32>, FxHashMap<(u8, u32), u32>);

fn build_site_split_sums(tensor: &ReducedSpliceTensor) -> SiteSplitSums {
    let (mut donor_sums, mut acceptor_sums) = (FxHashMap::default(), FxHashMap::default());
    for (&k, acc) in &tensor.junctions {
        let c = k.chrom_id();
        *donor_sums.entry((c, k.donor_pos())).or_insert(0) += acc.split;
        *acceptor_sums.entry((c, k.acceptor_pos())).or_insert(0) += acc.split;
    }
    (donor_sums, acceptor_sums)
}

#[inline]
fn eval_sample_jaccard_at(
    tensor: &ReducedSpliceTensor,
    sums: &SiteSplitSums,
    k: PackedJunctionKey,
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let (cid, d, a) = (k.chrom_id(), k.donor_pos(), k.acceptor_pos());
    let acc = tensor.junctions.get(&k).copied().unwrap_or_default();
    let d_sum = sums.0.get(&(cid, d)).copied().unwrap_or(acc.split);
    let a_sum = sums.1.get(&(cid, a)).copied().unwrap_or(acc.split);
    let (u_d, u_a) = (tensor.unsplit_at(cid, d), tensor.unsplit_at(cid, a));
    let denom_raw = u64::from(d_sum) + u64::from(a_sum) - u64::from(acc.split)
        + u64::from(u_d)
        + u64::from(u_a);
    #[expect(clippy::cast_precision_loss, reason = "counts <= 2^32 exact in f64")]
    let denom = (denom_raw as f64) + 2.0 * pseudocount;
    let jaccard = if denom > 0.0 && denom_raw > 0 {
        (f64::from(acc.split) + pseudocount) / denom
    } else {
        0.0
    };
    let total_denom = u32::try_from(denom_raw).unwrap_or(u32::MAX);
    (
        Fraser2JaccardRow {
            key: k,
            split_count: acc.split,
            h1_alt_count: acc.h1_alt,
            h2_ref_count: acc.h2_ref,
            donor_split_sum: d_sum,
            acceptor_split_sum: a_sum,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        },
        total_denom,
    )
}

/// Compute `FRASER 2.0` Intron Jaccard Index `J_{d,a}` across all observed junctions.
#[must_use]
pub fn compute_fraser2_jaccard(
    tensor: &ReducedSpliceTensor,
    pseudocount: f64,
) -> Vec<Fraser2JaccardRow> {
    compute_fraser2_jaccard_with_keys(tensor, pseudocount, &[], 0)
}

/// As [`compute_fraser2_jaccard`], plus a zero-split row for each `candidate_keys` junction absent
/// from `tensor` whose Jaccard denominator (site coverage) is at least `min_denom.max(1)`: complete
/// intron retention keeps its cell (`#357`).
#[must_use]
pub fn compute_fraser2_jaccard_with_keys(
    tensor: &ReducedSpliceTensor,
    pseudocount: f64,
    candidate_keys: &[PackedJunctionKey],
    min_denom: u32,
) -> Vec<Fraser2JaccardRow> {
    let mut keys: Vec<PackedJunctionKey> = tensor.junctions.keys().copied().collect();
    keys.extend_from_slice(candidate_keys);
    keys.sort_unstable();
    keys.dedup();
    jaccard_rows_over_sorted(tensor, pseudocount, &keys, min_denom)
}

/// Rows over sorted, deduplicated `keys` that already contain every `tensor` junction.
fn jaccard_rows_over_sorted(
    tensor: &ReducedSpliceTensor,
    pseudocount: f64,
    keys: &[PackedJunctionKey],
    min_denom: u32,
) -> Vec<Fraser2JaccardRow> {
    let sums = build_site_split_sums(tensor);
    keys.iter()
        .filter_map(|&k| {
            let (row, denom) = eval_sample_jaccard_at(tensor, &sums, k, pseudocount);
            (tensor.junctions.contains_key(&k) || denom >= min_denom.max(1)).then_some(row)
        })
        .collect()
}

/// Configuration for PULSAR's Intron-Jaccard Beta-Binomial cohort outlier screen.
#[derive(Debug, Copy, Clone, Serialize, Deserialize)]
pub struct Fraser2OutlierConfig {
    /// Intron Jaccard continuity pseudocount (`default = 0.1`).
    pub pseudocount: f64,
    /// Beta-binomial intra-class overdispersion prior (`default = 0.01`).
    pub rho_dispersion: f64,
    /// Minimum total Jaccard denominator `N_{i,j}` to test (`default = 10`).
    pub min_coverage: u32,
    /// Minimum effect size `|J_{i,j} - \mu_j|` cutoff (`default = 0.10`).
    pub min_delta_jaccard: f64,
    /// Maximum Benjamini-Hochberg adjusted FDR cutoff (`default = 0.10`).
    pub max_fdr: f64,
}

/// Type alias for [`Fraser2OutlierConfig`] used by cohort evaluation callers.
pub type Fraser2Config = Fraser2OutlierConfig;

impl Default for Fraser2OutlierConfig {
    fn default() -> Self {
        Self {
            pseudocount: DEFAULT_JACCARD_PSEUDOCOUNT,
            rho_dispersion: 0.01,
            min_coverage: 10,
            min_delta_jaccard: 0.10,
            max_fdr: 0.10,
        }
    }
}

/// Cohort-level Intron-Jaccard Beta-Binomial aberrant splicing outlier call for `(sample_idx, key)`.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2CohortOutlier {
    pub sample_idx: usize,
    pub row: Fraser2JaccardRow,
    pub total_denom: u32,
    pub cohort_mean_jaccard: f64,
    pub delta_jaccard: f64,
    pub z_score: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
}

/// Call Intron-Jaccard Beta-Binomial splicing outliers across `S >= 3` [`ReducedSpliceTensor`] samples.
#[must_use]
pub fn call_fraser2_cohort_outliers(
    cohort: &[ReducedSpliceTensor],
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2CohortOutlier> {
    recompute_cohort_leave_one_out_beta_binomial(&tensor_rows(cohort, cfg), cfg)
}

/// Per-sample rows over the cohort's junction union: a sample without split reads at a junction
/// keeps its exact zero-split cell (both sites' unsplit coverage) when that cell is testable.
fn tensor_rows(
    cohort: &[ReducedSpliceTensor],
    cfg: &Fraser2OutlierConfig,
) -> Vec<Vec<Fraser2JaccardRow>> {
    let mut keys: Vec<PackedJunctionKey> = cohort
        .iter()
        .flat_map(|t| t.junctions.keys().copied())
        .collect();
    keys.sort_unstable();
    keys.dedup();
    cohort
        .par_iter()
        .map(|t| jaccard_rows_over_sorted(t, cfg.pseudocount, &keys, cfg.min_coverage))
        .collect()
}

pub(crate) fn evaluate_cohort_tested_junctions(
    cohort: &[ReducedSpliceTensor],
    cfg: &Fraser2OutlierConfig,
) -> Vec<Fraser2CohortOutlier> {
    evaluate_cohort_rows_tested_junctions(&tensor_rows(cohort, cfg), cfg)
}

/// Recompute leave-one-out exact Beta-Binomial cohort outliers directly from [`Fraser2JaccardRow`] tables.
#[must_use]
pub fn recompute_cohort_leave_one_out_beta_binomial(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2Config,
) -> Vec<Fraser2CohortOutlier> {
    recompute_cohort_beta_binomial(cohort_rows, cfg).1
}

/// Every tested `(sample, junction)` cell (gene-level aggregation input).
pub(crate) fn evaluate_cohort_rows_tested_junctions(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2Config,
) -> Vec<Fraser2CohortOutlier> {
    screen_cohort_rows(cohort_rows, cfg, 1.0).2
}
