//! Single-indel split search over two error bitplanes (`best_range_indel_split`) and the exact
//! edit lower bound that lets callers skip it.

use crate::aligner_mate::valid_bitmask;
use crate::aligner_verify::count_range_ones;

/// Find the minimum-mismatch indel split `b` inside `r_lo..r_hi` between `ew_l` and `ew_r`.
#[must_use]
pub fn best_range_indel_split(
    ew_l: &[u64; 3],
    ew_r: &[u64; 3],
    range: (usize, usize),
    ins: usize,
) -> Option<(usize, usize)> {
    let (r_lo, r_hi) = range;
    if r_hi > 64 * ew_l.len() {
        return None; // past the read's bitplanes (a 192-bp tile with an off-by-indel caller range)
    }
    let b_min = r_lo + 4;
    let b_max = r_hi.checked_sub(ins + 4)?;
    if b_min > b_max {
        return None;
    }
    let mut cur = count_range_ones(ew_l, r_lo, b_min) + count_range_ones(ew_r, b_min + ins, r_hi);
    let (mut best_b, mut best_ed) = (b_min, cur);
    // Moving the split past `b` adds `l(b) - r(b + ins)`; only `l != r` bases change `cur`, and
    // only a `-1` step can set a new (first) minimum, so walk the set bits of `l ^ r`, 64 at a time.
    for base in (b_min..b_max).step_by(64) {
        let mask = valid_bitmask(b_max - base);
        let l = bits_from(ew_l, base) & mask;
        let mut x = (l ^ bits_from(ew_r, base + ins)) & mask;
        while x != 0 {
            let t = x.trailing_zeros() as usize;
            if (l >> t) & 1 != 0 {
                cur += 1;
            } else {
                cur -= 1;
                if cur < best_ed {
                    (best_b, best_ed) = (base + t + 1, cur);
                }
            }
            x &= x - 1;
        }
    }
    // Slide over the tie run of bases where both planes match (same edits, later split).
    while best_b < b_max {
        let either = bits_from(ew_l, best_b) | bits_from(ew_r, best_b + ins);
        let run = (either & valid_bitmask(b_max - best_b)).trailing_zeros() as usize;
        best_b += run.min(b_max - best_b);
        if run < 64 {
            break;
        }
    }
    Some((best_b, best_ed))
}

/// Whether every split of [`best_range_indel_split`] over `(0, m)` has `> t` edits: a split `b`
/// needs `<= t` left-prefix edits (`b <=` the `t+1`-th left error) and `<= t` right-suffix edits.
pub(crate) fn every_split_exceeds(
    ew_l: &[u64; 3],
    ew_r: &[u64; 3],
    (m, ins): (usize, usize),
    t: usize,
) -> bool {
    let lo = nth_one(ew_r, m, t + 1, true).map_or(4, |q| (q + 1).saturating_sub(ins).max(4));
    let hi = nth_one(ew_l, m, t + 1, false).unwrap_or(m);
    hi.min(m.saturating_sub(ins + 4)) < lo
}

/// Position of the `n`-th (1-based) set bit of `words[..m]`, counted from the end if `from_end`.
fn nth_one(words: &[u64; 3], len: usize, nth: usize, from_end: bool) -> Option<usize> {
    let mut left = nth;
    for i in 0..3 {
        let wi = if from_end { 2 - i } else { i };
        let mut bits = words[wi] & valid_bitmask(len.saturating_sub(wi * 64));
        let ones = bits.count_ones() as usize;
        if ones < left {
            left -= ones;
            continue;
        }
        for _ in 1..left {
            bits &= if from_end {
                !(1u64 << bits.ilog2())
            } else {
                bits - 1
            };
        }
        let bit = if from_end {
            bits.ilog2()
        } else {
            bits.trailing_zeros()
        };
        return Some(wi * 64 + bit as usize);
    }
    None
}

/// Bits `start..start + 64` of `words`, zero past the end.
#[inline]
fn bits_from(words: &[u64; 3], start: usize) -> u64 {
    let (w, o) = (start >> 6, start & 63);
    let lo = words.get(w).map_or(0, |x| x >> o);
    let hi = if o == 0 {
        0
    } else {
        words.get(w + 1).map_or(0, |x| x << (64 - o))
    };
    lo | hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn every_split_exceeds_only_when_the_best_split_has_more_than_t_edits() {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let mut pruned = 0;
        for _ in 0..200_000 {
            let mut planes = [[0u64; 3]; 2];
            for p in &mut planes {
                let density = rng.gen_range(1..30);
                for b in 0..192 {
                    p[b >> 6] |= u64::from(rng.gen_range(0..density) == 0) << (b & 63);
                }
            }
            let (m, ins, t) = (
                rng.gen_range(16..=192),
                rng.gen_range(0..=10),
                rng.gen_range(0..=24),
            );
            if every_split_exceeds(&planes[0], &planes[1], (m, ins), t) {
                pruned += 1;
                let best = best_range_indel_split(&planes[0], &planes[1], (0, m), ins);
                assert!(best.is_none_or(|(_, ed)| ed > t), "m={m} ins={ins} t={t}");
            }
        }
        assert!(pruned > 10_000, "the bound must prune: {pruned}");
    }
}
