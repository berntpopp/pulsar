//! Side-map tracking of per-junction maximum spliced overhang (`--out-sj`, STAR `SJ.out.tab` col 9).
//!
//! Allocated (`Some`) only when `--out-sj` is requested so default runs pay zero memory overhead
//! and [`super::JunctionAcc`]'s serialized shape stays unchanged.

use std::collections::BTreeMap;

use super::{
    CandidateJunction, HaplotypeTag, JunctionAcc, PackedJunctionKey, SpliceTensorConfig,
    SpliceTensorShard,
};

/// Optional side map of `max(min(left_anchor, right_anchor))` per junction.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct OverhangMap(Option<BTreeMap<PackedJunctionKey, u16>>);

impl OverhangMap {
    /// Create an overhang map, allocating the backing `BTreeMap` only when `enabled` is `true`.
    #[inline]
    #[must_use]
    pub fn new(enabled: bool) -> Self {
        Self(enabled.then(BTreeMap::new))
    }

    /// Enable tracking (allocating the backing map if not already allocated).
    #[inline]
    pub fn enable(&mut self) {
        self.0.get_or_insert_with(BTreeMap::new);
    }

    /// Return `true` when overhang tracking is enabled.
    #[inline]
    #[must_use]
    pub const fn is_enabled(&self) -> bool {
        self.0.is_some()
    }

    /// Record a candidate overhang for `key`, keeping the maximum observed value.
    #[inline]
    pub fn record(&mut self, key: PackedJunctionKey, overhang: u16) {
        if let Some(map) = &mut self.0 {
            map.entry(key)
                .and_modify(|cur| *cur = (*cur).max(overhang))
                .or_insert(overhang);
        }
    }

    /// Merge all entries from `other` into `self` by taking per-key `max`.
    pub fn merge_from(&mut self, other: Self) {
        let Some(src) = other.0 else {
            return;
        };
        let dst = self.0.get_or_insert_with(BTreeMap::new);
        for (k, v) in src {
            dst.entry(k).and_modify(|c| *c = (*c).max(v)).or_insert(v);
        }
    }

    /// Merge entries from `other` belonging to key partition `part` (`key.0 % parts == part`).
    pub fn merge_part(&mut self, other: &Self, part: u64, parts: u64) {
        let Some(src) = &other.0 else {
            return;
        };
        let p = parts.max(1);
        let dst = self.0.get_or_insert_with(BTreeMap::new);
        for (&k, &v) in src {
            if k.0 % p == part {
                dst.entry(k).and_modify(|c| *c = (*c).max(v)).or_insert(v);
            }
        }
    }

    /// Retain only keys for which `keep(key)` returns `true`.
    pub fn retain_keys(&mut self, keep: impl Fn(&PackedJunctionKey) -> bool) {
        if let Some(map) = &mut self.0 {
            map.retain(|k, _| keep(k));
        }
    }

    /// Maximum observed overhang for `key`, or `0` if untracked / absent.
    #[inline]
    #[must_use]
    pub fn get(&self, key: PackedJunctionKey) -> u16 {
        self.0
            .as_ref()
            .and_then(|m| m.get(&key).copied())
            .unwrap_or(0)
    }

    /// Borrow the underlying `BTreeMap` when tracking is enabled.
    #[inline]
    #[must_use]
    pub const fn as_map(&self) -> Option<&BTreeMap<PackedJunctionKey, u16>> {
        self.0.as_ref()
    }
}

impl SpliceTensorShard {
    /// Construct a shard with optional `--out-sj` overhang tracking.
    #[must_use]
    pub fn new_with_overhang(cfg: SpliceTensorConfig, track_overhang: bool) -> Self {
        let mut shard = Self::new(cfg);
        if track_overhang {
            shard.enable_overhang_tracking();
        }
        shard
    }

    /// Enable side-map overhang tracking on this shard.
    #[inline]
    pub fn enable_overhang_tracking(&mut self) {
        self.overhangs.enable();
    }

    /// Return `true` if side-map overhang tracking is enabled on this shard.
    #[inline]
    #[must_use]
    pub const fn tracks_overhang(&self) -> bool {
        self.overhangs.is_enabled()
    }

    /// Validate per-mate overhangs, tally `max_overhang` when enabled, and deduplicate junctions
    /// across `R1`/`R2` of a single fragment.
    pub(super) fn observe_junctions(
        &mut self,
        chrom_id: u8,
        haplotype: HaplotypeTag,
        junctions: &[CandidateJunction],
    ) {
        let m_u16 = self.cfg.min_anchor;
        let mut seen_keys = [PackedJunctionKey(0); 16];
        let mut n_seen = 0usize;
        let mut seen_spill = Vec::new();
        // A junction that one mate places uniquely is not ambiguous: look at those mates first.
        let (unique, multi) = [false, true]
            .map(|m| junctions.iter().filter(move |j| j.ambiguous == m))
            .into();
        for cand in unique.chain(multi) {
            if cand.left_anchor < m_u16 || cand.right_anchor < m_u16 {
                continue;
            }
            let Some(key) =
                PackedJunctionKey::new(chrom_id, cand.donor_pos, cand.acceptor_pos, cand.strand)
            else {
                continue;
            };
            self.overhangs
                .record(key, cand.left_anchor.min(cand.right_anchor));
            if !seen_keys[..n_seen].contains(&key) && !seen_spill.contains(&key) {
                *self.junctions.entry(key).or_default() +=
                    JunctionAcc::hits(1, haplotype, cand.ambiguous);
                if n_seen < seen_keys.len() {
                    seen_keys[n_seen] = key;
                    n_seen += 1;
                } else {
                    seen_spill.push(key);
                }
            }
        }
    }
}
