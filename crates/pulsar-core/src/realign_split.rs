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
    every_range_split_exceeds(ew_l, ew_r, (0, m), ins, t)
}

/// Whether every split of [`best_range_indel_split`] over `(r_lo, r_hi)` has `> t` edits.
pub(crate) fn every_range_split_exceeds(
    ew_l: &[u64; 3],
    ew_r: &[u64; 3],
    (r_lo, r_hi): (usize, usize),
    ins: usize,
    t: usize,
) -> bool {
    let b_min = r_lo + 4;
    let Some(b_max) = r_hi.checked_sub(ins + 4) else {
        return true;
    };
    if b_min > b_max {
        return true;
    }
    let lo = nth_one_in_range(ew_r, (r_lo, r_hi), t + 1, true)
        .map_or(b_min, |q| (q + 1).saturating_sub(ins).max(b_min));
    let hi = nth_one_in_range(ew_l, (r_lo, r_hi), t + 1, false).unwrap_or(r_hi);
    hi.min(b_max) < lo
}

/// Position of the `n`-th (1-based) set bit of `words[r_lo..r_hi]`, counted from the end if `from_end`.
fn nth_one_in_range(
    words: &[u64; 3],
    (r_lo, r_hi): (usize, usize),
    nth: usize,
    from_end: bool,
) -> Option<usize> {
    let mut left = nth;
    for i in 0..3 {
        let wi = if from_end { 2 - i } else { i };
        let ws = wi * 64;
        let lo = r_lo.max(ws);
        let hi = r_hi.min(ws + 64);
        if lo >= hi {
            continue;
        }
        let mut bits = words[wi] & (valid_bitmask(hi - lo) << (lo - ws));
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
        return Some(ws + bit as usize);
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
            let (r_lo, r_hi, ins, t) = (
                rng.gen_range(0..=160),
                rng.gen_range(16..=192),
                rng.gen_range(0..=10),
                rng.gen_range(0..=24),
            );
            let m = r_hi;
            if every_split_exceeds(&planes[0], &planes[1], (m, ins), t) {
                pruned += 1;
                let best = best_range_indel_split(&planes[0], &planes[1], (0, m), ins);
                assert!(best.is_none_or(|(_, ed)| ed > t), "m={m} ins={ins} t={t}");
            }
            if r_lo < r_hi
                && every_range_split_exceeds(&planes[0], &planes[1], (r_lo, r_hi), ins, t)
            {
                let best = best_range_indel_split(&planes[0], &planes[1], (r_lo, r_hi), ins);
                assert!(
                    best.is_none_or(|(_, ed)| ed > t),
                    "range=({r_lo},{r_hi}) ins={ins} t={t}"
                );
            }
        }
        assert!(pruned > 10_000, "the bound must prune: {pruned}");
    }

    type PlanePair = ([u64; 3], [u64; 3]);

    fn oracle_one_indel(
        (s_l, ew_l, aw_l): (i8, &[u64; 3], &[u64; 3]),
        (s_r, ew_r, aw_r): (i8, &[u64; 3], &[u64; 3]),
        (m, base_errs, max_edits): (usize, usize, u8),
    ) -> Option<(usize, crate::realign_myers::GappedIndelHit)> {
        let delta = s_r.saturating_sub(s_l);
        let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
        let (split, ed_sum) = best_range_indel_split(ew_l, ew_r, (0, m), ins)?;
        if ed_sum + 2 > base_errs || ed_sum * 8 > m {
            return None;
        }
        let indel_bp = delta.unsigned_abs();
        let ed_u8 = u8::try_from(ed_sum).unwrap_or(u8::MAX);
        let score = ed_u8.saturating_add(1 + (indel_bp >> 3));
        if score > max_edits {
            return None;
        }
        let b_u8 = u8::try_from(split).ok()?;
        let alts = count_range_ones(aw_l, 0, split) + count_range_ones(aw_r, split + ins, m);
        Some((
            ed_sum,
            crate::realign_myers::GappedIndelHit {
                left_shift: s_l,
                right_shift: s_r,
                indel1: (b_u8, delta),
                indel2: None,
                score,
                core_edits: ed_u8.saturating_add(indel_bp),
                alt_matches: u8::try_from(alts).unwrap_or(0),
            },
        ))
    }

    fn oracle_side_indel(
        all: &[PlanePair; 41],
        s_1: i8,
        range: (usize, usize),
        is_left: bool,
    ) -> Option<(i8, usize, i8, usize, PlanePair)> {
        let ew_1 = &all[usize::try_from(s_1 + 20).unwrap_or(20)].0;
        let mut best: Option<(usize, u8, i8, usize, i8, usize, PlanePair)> = None;
        for mag in 1..=10i8 {
            for delta in [-mag, mag] {
                let s_o = if is_left {
                    s_1.saturating_sub(delta)
                } else {
                    s_1.saturating_add(delta)
                };
                let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
                let p_o = all[usize::try_from(s_o + 20).unwrap_or(20)];
                let (ew_l, ew_r) = if is_left {
                    (&p_o.0, ew_1)
                } else {
                    (ew_1, &p_o.0)
                };
                if let Some((b, ed)) = best_range_indel_split(ew_l, ew_r, range, ins)
                    && best.is_none_or(|cur| (ed, mag.unsigned_abs()) < (cur.0, cur.1))
                {
                    best = Some((ed, mag.unsigned_abs(), s_o, b, delta, ins, p_o));
                }
            }
        }
        best.map(|(_, _, s_o, b, delta, ins, p_o)| (s_o, b, delta, ins, p_o))
    }

    fn oracle_mid_two_indels(
        (s_1, m_r): (i8, usize),
        all: &[PlanePair; 41],
        (m, base_errs, max_edits): (usize, usize, u8),
    ) -> Option<(usize, crate::realign_myers::GappedIndelHit)> {
        let (ew_1, aw_1) = &all[usize::try_from(s_1 + 20).unwrap_or(20)];
        let (s_0, b1, d1, ins1, p_0) = oracle_side_indel(all, s_1, (0, m_r), true)?;
        let (s_2, b2, d2, ins2, p_2) = oracle_side_indel(all, s_1, (b1 + ins1, m), false)?;
        if b2 < b1 + ins1 + 6 {
            return None;
        }
        let ed = count_range_ones(&p_0.0, 0, b1)
            + count_range_ones(ew_1, b1 + ins1, b2)
            + count_range_ones(&p_2.0, b2 + ins2, m);
        if ed + 3 > base_errs || ed * 8 > m {
            return None;
        }
        let indel_bp = d1.unsigned_abs().saturating_add(d2.unsigned_abs());
        let ed_u8 = u8::try_from(ed).unwrap_or(u8::MAX);
        let score = ed_u8.saturating_add(2 + (indel_bp >> 3));
        if score > max_edits {
            return None;
        }
        let alts = count_range_ones(&p_0.1, 0, b1)
            + count_range_ones(aw_1, b1 + ins1, b2)
            + count_range_ones(&p_2.1, b2 + ins2, m);
        Some((
            ed,
            crate::realign_myers::GappedIndelHit {
                left_shift: s_0,
                right_shift: s_2,
                indel1: (u8::try_from(b1).ok()?, d1),
                indel2: Some((u8::try_from(b2).ok()?, d2)),
                score,
                core_edits: ed_u8.saturating_add(indel_bp),
                alt_matches: u8::try_from(alts).unwrap_or(0),
            },
        ))
    }

    fn oracle_neighbor_mid(
        read: &crate::seq::PackedRead2Bit,
        all: &[PlanePair; 41],
        bound: usize,
        is_right: bool,
    ) -> Option<(i8, usize)> {
        let m = usize::from(read.len);
        let anchor = if is_right {
            (bound + 8).min(m.saturating_sub(5))
        } else {
            bound.saturating_sub(8)
        };
        let mut bm: Option<(usize, i8, usize)> = None;
        for mag in 1..=10i8 {
            for s_1 in [-mag, mag] {
                let ew_1 = &all[usize::try_from(s_1 + 20).unwrap_or(20)].0;
                let (ml, mr) =
                    crate::aligner_verify::find_xdrop_core(ew_1, &read.hq_mask, m, anchor);
                let span = if is_right {
                    mr.saturating_sub(bound.max(ml))
                } else {
                    bound.min(mr).saturating_sub(ml)
                };
                let m_r = if is_right { mr } else { bound.max(mr) };
                if span >= 8 && m_r + 6 <= m && bm.is_none_or(|(bs, _, _)| span > bs) {
                    bm = Some((span, s_1, m_r));
                }
            }
        }
        bm.map(|(_, s_1, m_r)| (s_1, m_r))
    }

    fn oracle_unpruned_gapped(
        read: &crate::seq::PackedRead2Bit,
        all: &[PlanePair; 41],
        core: (usize, usize),
        max_edits: u8,
    ) -> Option<crate::realign_myers::GappedIndelHit> {
        let m = usize::from(read.len);
        let base = all[20];
        let base_errs = count_range_ones(&base.0, 0, m);
        if m < 16 || base_errs < 2 {
            return None;
        }
        let mut best1: Option<(usize, crate::realign_myers::GappedIndelHit)> = None;
        for mag in 1..=10i8 {
            for s in [-mag, mag] {
                let p_s = all[usize::try_from(s + 20).unwrap_or(20)];
                let lim = (m, base_errs, max_edits);
                for cand in [
                    oracle_one_indel((0, &base.0, &base.1), (s, &p_s.0, &p_s.1), lim),
                    oracle_one_indel((s, &p_s.0, &p_s.1), (0, &base.0, &base.1), lim),
                ]
                .into_iter()
                .flatten()
                {
                    if best1.is_none_or(|(b_ed, b_h)| {
                        (cand.0, cand.1.indel1.1.unsigned_abs())
                            < (b_ed, b_h.indel1.1.unsigned_abs())
                    }) {
                        best1 = Some(cand);
                    }
                }
            }
        }
        if best1.is_some_and(|(ed, _)| ed <= 1) {
            return best1.map(|(_, h)| h);
        }
        let mut cands = Vec::new();
        if core.0 >= 6 && core.1 + 6 <= m && core.1 >= core.0 + 6 {
            cands.push((0i8, core.1));
        }
        if core.1 + 12 <= m {
            cands.extend(oracle_neighbor_mid(read, all, core.1, true));
        }
        if core.0 >= 12 {
            cands.extend(oracle_neighbor_mid(read, all, core.0, false));
        }
        let mut best2: Option<(usize, crate::realign_myers::GappedIndelHit)> = None;
        for cm in cands {
            if let Some(c) = oracle_mid_two_indels(cm, all, (m, base_errs, max_edits))
                && best2.is_none_or(|(b_ed, b_h)| (c.0, c.1.core_edits) < (b_ed, b_h.core_edits))
            {
                best2 = Some(c);
            }
        }
        match (best1, best2) {
            (Some((ed1, _)), Some((ed2, h2))) if ed2 + 2 <= ed1 => Some(h2),
            (None, Some((_, h2))) => Some(h2),
            (Some((_, h1)), _) => Some(h1),
            (None, None) => None,
        }
    }

    fn plant_random_planes(rng: &mut ChaCha8Rng, m: usize) -> [PlanePair; 41] {
        let mut all = [([0u64; 3], [0u64; 3]); 41];
        for (ew, aw) in &mut all {
            let density = rng.gen_range(2..=20);
            for b in 0..m {
                ew[b >> 6] |= u64::from(rng.gen_range(0..density) == 0) << (b & 63);
                aw[b >> 6] |= u64::from(rng.gen_range(0..32) == 0) << (b & 63);
            }
        }
        // Plant clean 1-indel or 2-indel low-error segments to exercise pruning & tie-breaks heavily.
        let (s_a, s_b) = (rng.gen_range(0..41), rng.gen_range(0..41));
        let split1 = rng.gen_range(5..m.saturating_sub(10).max(6));
        let split2 = rng.gen_range(split1.min(m - 1)..m);
        for b in 0..split1 {
            all[s_a].0[b >> 6] &= !(1u64 << (b & 63));
        }
        for b in split1..split2 {
            all[20].0[b >> 6] &= !(1u64 << (b & 63));
        }
        for b in split2..m {
            all[s_b].0[b >> 6] &= !(1u64 << (b & 63));
        }
        all
    }

    #[test]
    fn realign_abridged_gapped_matches_unpruned_oracle() {
        let mut rng = ChaCha8Rng::seed_from_u64(4_099);
        let (mut n_one, mut n_two) = (0usize, 0usize);
        for case in 0..2_500 {
            let m = rng.gen_range(24..=150);
            let read = crate::seq::PackedRead2Bit::from_ascii(&vec![b'A'; m], &vec![b'I'; m]);
            let all = plant_random_planes(&mut rng, m);
            let core_l = rng.gen_range(0..m >> 1);
            let core_r = rng.gen_range(core_l..=m);
            let max_edits = rng.gen_range(1..=14);
            let base = all[20];
            let got = crate::realign_myers::realign_abridged_gapped(
                &read,
                (&base.0, &base.1),
                (core_l, core_r),
                max_edits,
                |s| all[usize::try_from(s + 20).unwrap_or(20)],
            );
            let want = oracle_unpruned_gapped(&read, &all, (core_l, core_r), max_edits);
            assert_eq!(
                got, want,
                "case {case} m={m} core=({core_l},{core_r}) max_ed={max_edits}"
            );
            if let Some(h) = got {
                if h.indel2.is_some() {
                    n_two += 1;
                } else {
                    n_one += 1;
                }
            }
        }
        assert!(
            n_one > 100 && n_two > 20,
            "must cover both 1- and 2-indel hits: {n_one}/{n_two}"
        );
    }
}
