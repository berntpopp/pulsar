//! Sorted per-chromosome position sums (`--out-vcf` accumulator) and the in-place sorted merge
//! shared with the coverage delta compaction.
//!
//! Appends go to a buffer that is folded into the sorted run once it reaches a quarter of it, so a
//! distinct position costs about `1.25` entries of `4 + size_of::<V>()` bytes. The hash maps this
//! replaces cost 2-4x that (load-factor slack, power-of-two growth, a transient copy per rehash)
//! and a random cache miss per base.

/// Merge the position-sorted `add` into the position-sorted `run` in place (back to front, no
/// second copy of `run`); equal positions stay adjacent for the caller to coalesce.
pub(crate) fn merge_sorted_into<T: Copy>(run: &mut Vec<T>, add: &[T], pos: impl Fn(&T) -> u32) {
    let (mut n_run, mut n_add) = (run.len(), add.len());
    let Some(&fill) = add.first() else {
        return;
    };
    run.resize(n_run + n_add, fill);
    for dst in (0..run.len()).rev() {
        if n_add == 0 {
            break; // the rest of `run` is already in place
        }
        if n_run > 0 && pos(&run[n_run - 1]) > pos(&add[n_add - 1]) {
            n_run -= 1;
            run[dst] = run[n_run];
        } else {
            n_add -= 1;
            run[dst] = add[n_add];
        }
    }
}

/// A summable value; entries summing to `Default` are dropped.
pub(crate) trait SumValue: Copy + Default + PartialEq {
    fn add(&mut self, other: Self);
}

impl SumValue for i32 {
    fn add(&mut self, other: Self) {
        *self += other;
    }
}

impl SumValue for [i32; 2] {
    fn add(&mut self, other: Self) {
        for (d, s) in self.iter_mut().zip(other) {
            *d += s;
        }
    }
}

impl SumValue for [u32; 4] {
    fn add(&mut self, other: Self) {
        for (d, s) in self.iter_mut().zip(other) {
            *d = d.saturating_add(s);
        }
    }
}

const MIN_PENDING: usize = 1 << 16;

#[derive(Debug, Clone, Default)]
struct ChromSums<V> {
    sorted: Vec<(u32, V)>,
    pending: Vec<(u32, V)>,
}

impl<V: SumValue> ChromSums<V> {
    /// Merge `pending` into `sorted` in place (back to front), then coalesce equal positions.
    fn fold(&mut self) {
        if self.pending.is_empty() {
            return;
        }
        self.pending.sort_unstable_by_key(|e| e.0);
        let run = &mut self.sorted;
        merge_sorted_into(run, &self.pending, |e| e.0);
        let mut kept = 0usize;
        for src in 0..run.len() {
            let e = run[src];
            if kept > 0 && run[kept - 1].0 == e.0 {
                run[kept - 1].1.add(e.1);
            } else {
                run[kept] = e;
                kept += 1;
            }
        }
        run.truncate(kept);
        run.retain(|e| e.1 != V::default());
        self.pending.clear();
    }
}

/// Sorted per-chromosome position sums with an append buffer.
#[derive(Debug, Clone, Default)]
pub(crate) struct PosSums<V> {
    chroms: Vec<ChromSums<V>>,
}

impl<V: SumValue> PosSums<V> {
    /// Add `v` at `(cid, pos)`.
    pub(crate) fn add(&mut self, (cid, pos): (u8, u32), v: V) {
        let i = usize::from(cid);
        if self.chroms.len() <= i {
            self.chroms.resize_with(i + 1, ChromSums::default);
        }
        let c = &mut self.chroms[i];
        c.pending.push((pos, v));
        if c.pending.len() >= (c.sorted.len() >> 2).max(MIN_PENDING) {
            c.fold();
        }
    }

    /// Add every entry of `other`.
    pub(crate) fn merge(&mut self, other: &Self) {
        for (cid, c) in (0..=u8::MAX).zip(&other.chroms) {
            for &(pos, v) in c.sorted.iter().chain(&c.pending) {
                self.add((cid, pos), v);
            }
        }
    }

    /// Add the entries of `other`'s chromosomes with `cid % parts == part`.
    pub(crate) fn merge_part(&mut self, other: &Self, part: u64, parts: u64) {
        let picked = (0..=u8::MAX)
            .zip(&other.chroms)
            .filter(|(c, _)| u64::from(*c) % parts == part);
        for (cid, c) in picked {
            for &(pos, v) in c.sorted.iter().chain(&c.pending) {
                self.add((cid, pos), v);
            }
        }
    }

    /// Add all of `other`, moving each chromosome that `self` does not hold yet.
    pub(crate) fn absorb(&mut self, other: Self) {
        for (cid, c) in (0..=u8::MAX).zip(other.chroms) {
            let i = usize::from(cid);
            if self
                .chroms
                .get(i)
                .is_none_or(|s| s.sorted.is_empty() && s.pending.is_empty())
            {
                if self.chroms.len() <= i {
                    self.chroms.resize_with(i + 1, ChromSums::default);
                }
                self.chroms[i] = c;
            } else {
                for (pos, v) in c.sorted.into_iter().chain(c.pending) {
                    self.add((cid, pos), v);
                }
            }
        }
    }

    /// Number of chromosome slots (`cid < n_chroms()`).
    pub(crate) fn n_chroms(&self) -> usize {
        self.chroms.len()
    }

    /// Non-zero sums of chromosome `cid` in position order; copies only the pending buffer
    /// (at most a quarter of the chromosome), so chromosomes can be walked in parallel.
    pub(crate) fn chrom_iter(&self, cid: usize) -> impl Iterator<Item = (u32, V)> + '_ {
        let (run, mut add) = self.chroms.get(cid).map_or((&[][..], Vec::new()), |c| {
            (&c.sorted[..], c.pending.clone())
        });
        add.sort_unstable_by_key(|e| e.0);
        let (mut run, mut add) = (run.iter().copied().peekable(), add.into_iter().peekable());
        std::iter::from_fn(move || {
            loop {
                let take_add = match (run.peek(), add.peek()) {
                    (None, None) => return None,
                    (Some(r), Some(a)) => a.0 < r.0,
                    (r, _) => r.is_none(),
                };
                let mut e = if take_add { add.next() } else { run.next() }?;
                while let Some(x) = run.next_if(|x| x.0 == e.0) {
                    e.1.add(x.1);
                }
                while let Some(x) = add.next_if(|x| x.0 == e.0) {
                    e.1.add(x.1);
                }
                if e.1 != V::default() {
                    return Some(e);
                }
            }
        })
    }

    /// Bytes of the stored entries (sorted + pending).
    #[cfg(test)]
    pub(crate) fn entry_bytes(&self) -> usize {
        let e = size_of::<(u32, V)>();
        self.chroms
            .iter()
            .map(|c| (c.sorted.len() + c.pending.len()) * e)
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use std::collections::BTreeMap;

    use super::PosSums;

    #[test]
    fn sums_match_a_btreemap_across_folds_and_merges() {
        let mut rng = ChaCha8Rng::seed_from_u64(9);
        let (mut a, mut b, mut want) = (
            PosSums::<i32>::default(),
            PosSums::default(),
            BTreeMap::new(),
        );
        for n in 0..400_000 {
            let (key, d) = (
                (rng.gen_range(0..3u8), rng.gen_range(0..50_000u32)),
                rng.gen_range(-2..3),
            );
            *want.entry(key).or_insert(0) += d;
            if n % 3 == 0 { &mut b } else { &mut a }.add(key, d);
        }
        a.merge(&b);
        want.retain(|_, v| *v != 0);
        let got: BTreeMap<(u8, u32), i32> = (0..a.n_chroms())
            .zip(0..=u8::MAX)
            .flat_map(|(c, c8)| a.chrom_iter(c).map(move |(p, v)| ((c8, p), v)))
            .collect();
        assert_eq!(got, want);
    }

    #[test]
    fn merge_reaches_chromosome_255() {
        let (mut a, mut b) = (PosSums::<i32>::default(), PosSums::default());
        b.add((u8::MAX, 7), 3);
        a.merge(&b);
        assert_eq!(a.chrom_iter(255).collect::<Vec<_>>(), [(7, 3)]);
    }
}
