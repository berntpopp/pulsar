//! Dense CSR seed table (`.pidx` v3): the records of every bucket stored back to back, in the
//! chain order of the 64 B bucket layout, plus one `u32` start offset per bucket.
//!
//! The 64 B layout keeps 2^b buckets of 8 slots; at 3.3 seeds per bucket on `GRCh38` 59 % of its
//! 8 GiB is empty. The dense table holds the same records in about 3.8 GiB. A probe reads the
//! offset pair, then the run; [`probe_dense_into`] replays the bucket layout's chunking (8 or
//! 7 + chain slots, then 7 per overflow bucket) so hits, their order, the per-chunk MCS fallback
//! and the `max_hits` cut-off are identical.

use rayon::prelude::*;

use crate::aligner::{IndexLimitError, validate_hash_index_view_chains};
use crate::index::{PulsarHashIndexView, PulsarHashRecord};
pub use crate::index_simd::{prefetch_dense_offsets, prefetch_dense_run, probe_dense_into};

/// Owned dense seed table: `offsets[b]..offsets[b + 1]` is bucket `b`'s run in `records`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DenseHashIndex {
    pub offsets: Vec<u32>,
    pub records: Vec<PulsarHashRecord>,
}

/// Borrowed view over a [`DenseHashIndex`] (owned vectors or a memory-mapped `.pidx` v3).
#[derive(Debug, Clone, Copy)]
pub struct DenseHashIndexView<'a> {
    pub offsets: &'a [u32],
    pub records: &'a [PulsarHashRecord],
}

impl DenseHashIndexView<'_> {
    /// Number of hash buckets (`offsets.len() - 1`).
    #[inline]
    #[must_use]
    pub const fn num_buckets(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Records of bucket `b`, in chain order.
    #[inline]
    #[must_use]
    pub fn bucket(&self, b: usize) -> &[PulsarHashRecord] {
        &self.records[self.offsets[b] as usize..self.offsets[b + 1] as usize]
    }
}

impl DenseHashIndex {
    /// Borrow as a [`DenseHashIndexView`].
    #[inline]
    #[must_use]
    pub fn as_view(&self) -> DenseHashIndexView<'_> {
        DenseHashIndexView {
            offsets: &self.offsets,
            records: &self.records,
        }
    }

    /// Number of hash buckets.
    #[inline]
    #[must_use]
    pub const fn num_buckets(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Convert a 64 B bucket table exactly: each bucket's hit records in chain order (primary
    /// slots, then each overflow bucket), control and empty slots dropped.
    pub fn try_from_buckets(view: PulsarHashIndexView<'_>) -> Result<Self, IndexLimitError> {
        const GROUP: usize = 4_096;
        validate_hash_index_view_chains(&view)?;
        let n = view.primary.len();
        let mut offsets = vec![0u32; n + 1];
        offsets[..n].par_iter_mut().enumerate().for_each(|(b, o)| {
            for_each_chain_record(view, b, |_| *o += 1);
        });
        let mut acc = 0u32;
        for o in &mut offsets {
            let c = *o;
            *o = acc;
            acc = acc
                .checked_add(c)
                .ok_or(IndexLimitError::OverflowChainExhausted {
                    index: u32::MAX,
                    max: u32::MAX,
                })?;
        }
        let mut records = vec![PulsarHashRecord::EMPTY; acc as usize];
        let mut groups = Vec::with_capacity(n.div_ceil(GROUP));
        let mut rest = records.as_mut_slice();
        for g in (0..n).step_by(GROUP) {
            let len = offsets[(g + GROUP).min(n)] - offsets[g];
            let (head, tail) = core::mem::take(&mut rest).split_at_mut(len as usize);
            groups.push(head);
            rest = tail;
        }
        groups.into_par_iter().enumerate().for_each(|(gi, dst)| {
            let mut i = 0;
            for b in gi * GROUP..((gi + 1) * GROUP).min(n) {
                for_each_chain_record(view, b, |r| {
                    dst[i] = r;
                    i += 1;
                });
            }
        });
        Ok(Self { offsets, records })
    }
}

/// Visit bucket `b`'s hit records in chain order; `view` must pass `validate_hash_index_view_chains`.
fn for_each_chain_record(
    view: PulsarHashIndexView<'_>,
    b: usize,
    mut f: impl FnMut(PulsarHashRecord),
) {
    let mut bucket = &view.primary[b];
    loop {
        bucket
            .records
            .iter()
            .filter(|r| !r.is_control())
            .for_each(|&r| f(r));
        match bucket.records[7].as_chain_bloom() {
            Some((_, next)) => bucket = &view.overflow[next],
            None => return,
        }
    }
}

/// Validate a dense table: a power-of-two bucket count `>= 64`, `offsets[0] == 0`, non-decreasing
/// offsets, and `offsets[last] == records.len()`, so every [`DenseHashIndexView::bucket`] is in bounds.
pub fn validate_dense_hash_index(view: &DenseHashIndexView<'_>) -> Result<(), IndexLimitError> {
    let n = view.num_buckets();
    let bad = |index: usize| IndexLimitError::OverflowChainExhausted {
        index: u32::try_from(index).unwrap_or(u32::MAX),
        max: u32::try_from(view.records.len()).unwrap_or(u32::MAX),
    };
    if n < 64 || !n.is_power_of_two() {
        return Err(bad(n));
    }
    if view.offsets[0] != 0 || view.offsets[n] as usize != view.records.len() {
        return Err(bad(view.offsets[n] as usize));
    }
    match view.offsets.par_windows(2).position_any(|w| w[0] > w[1]) {
        Some(b) => Err(bad(b)),
        None => Ok(()),
    }
}
