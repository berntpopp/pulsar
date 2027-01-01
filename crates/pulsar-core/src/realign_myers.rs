//! Banded 1- and 2-indel gapped realignment on dual-allele error bitplanes.

use crate::aligner_verify::{count_range_ones, find_xdrop_core};
use crate::realign_split::{
    best_range_indel_split, every_range_split_exceeds, every_split_exceeds,
};
use crate::seq::PackedRead2Bit;

/// Dual-allele error and VCF-ALT bitplane pair (`[err_words, alt_words]`).
pub type PlanePair = ([u64; 3], [u64; 3]);

/// Result of 1- or 2-indel gapped bitplane alignment across `[0..m)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GappedIndelHit {
    /// Shift of the 5'-most segment diagonal relative to base `diag` (`d_start = diag + left_shift`).
    pub left_shift: i8,
    /// Shift of the 3'-most segment diagonal relative to base `diag` (`d_stop = diag + right_shift`).
    pub right_shift: i8,
    /// Primary indel `(read_pos, delta)` where `delta > 0` is deletion and `delta < 0` is insertion.
    pub indel1: (u8, i8),
    /// Optional second indel `(read_pos, delta)` with `indel2.0 > indel1.0`.
    pub indel2: Option<(u8, i8)>,
    /// Alignment ranking score (`edit_distance` field on `MateAlignment`).
    pub score: u8,
    /// Total edit operations (`mismatches + total_indel_bp`, `core_edits` field on `MateAlignment`).
    pub core_edits: u8,
    /// Total VCF ALT allele matches across all aligned segments.
    pub alt_matches: u8,
}

/// Banded 1- and 2-indel bitplane solver (`|delta| <= 10 bp`) over a genomic or spliced locus.
pub fn realign_abridged_gapped(
    read: &PackedRead2Bit,
    base_planes: (&[u64; 3], &[u64; 3]),
    core: (usize, usize),
    max_edits: u8,
    diff_fn: impl Fn(i8) -> PlanePair,
) -> Option<GappedIndelHit> {
    let m = usize::from(read.len);
    let base_pair: PlanePair = (*base_planes.0, *base_planes.1);
    let base_errs = count_range_ones(&base_pair.0, 0, m);
    if m < 16 || base_errs < 2 {
        return None;
    }
    let ends = BaseErrorEnds::new(&base_pair.0, m);
    let mut planes = [([0u64; 3], [0u64; 3]); 21];
    planes[10] = base_pair;
    let mut best1: Option<(usize, GappedIndelHit)> = None;

    for mag in 1..=10i8 {
        for s in [-mag, mag] {
            let p_s = diff_fn(s);
            planes[usize::try_from(s + 10).unwrap_or(10)] = p_s;
            let cap = best1.map_or(usize::MAX, |(ed, _)| ed.saturating_sub(1));
            let limits = (m, base_errs, max_edits);
            for cand in [
                eval_one_indel_pair((0, &base_pair), (s, &p_s), limits, cap, (&ends, true)),
                eval_one_indel_pair((s, &p_s), (0, &base_pair), limits, cap, (&ends, false)),
            ]
            .into_iter()
            .flatten()
            {
                if best1.is_none_or(|(b_ed, b_h)| {
                    (cand.0, cand.1.indel1.1.unsigned_abs()) < (b_ed, b_h.indel1.1.unsigned_abs())
                }) {
                    best1 = Some(cand);
                }
            }
            if best1.is_some_and(|(ed, _)| ed == 0) {
                return best1.map(|(_, h)| h);
            }
        }
    }
    if best1.is_some_and(|(ed, _)| ed <= 1) {
        return best1.map(|(_, h)| h);
    }
    let Some(max_ed2) = base_errs.checked_sub(3).and_then(|a| {
        usize::from(max_edits)
            .checked_sub(2)
            .map(|b| a.min(b).min(m >> 3))
    }) else {
        return best1.map(|(_, h)| h);
    };
    let max_ed2 = best1.map_or(max_ed2, |(ed1, _)| max_ed2.min(ed1.saturating_sub(2)));
    let best2 = solve_two_indels(
        read,
        &planes,
        core,
        (m, base_errs, max_edits, max_ed2),
        &diff_fn,
    );
    match (best1, best2) {
        (Some((ed1, _)), Some((ed2, h2))) if ed2 + 2 <= ed1 => Some(h2),
        (None, Some((_, h2))) => Some(h2),
        (Some((_, h1)), _) => Some(h1),
        (None, None) => None,
    }
}

/// Largest edit cap of [`eval_one_indel_pair`]: `m >> 3` at `m = 192`.
const MAX_SPLIT_EDITS: usize = 24;

/// Positions of the first and last errors of the base diagonal, which is one side of every pair.
struct BaseErrorEnds {
    /// `first[t]`: the `t + 1`-th error, or `m`.
    first: [u8; MAX_SPLIT_EDITS + 1],
    /// `last[t]`: one past the `t + 1`-th last error, or 0.
    last: [u8; MAX_SPLIT_EDITS + 1],
}

impl BaseErrorEnds {
    #[expect(clippy::cast_possible_truncation, reason = "positions <= m <= 192")]
    fn new(ew: &[u64; 3], m: usize) -> Self {
        let (mut first, mut last) = ([m as u8; 25], [0u8; 25]);
        let mut n = 0;
        'f: for (w, &word) in ew.iter().enumerate() {
            let mut x = word;
            while x != 0 {
                if n == first.len() {
                    break 'f;
                }
                first[n] = (w * 64 + x.trailing_zeros() as usize) as u8;
                n += 1;
                x &= x - 1;
            }
        }
        n = 0;
        'l: for (w, &word) in ew.iter().enumerate().rev() {
            let mut x = word;
            while x != 0 {
                if n == last.len() {
                    break 'l;
                }
                let b = x.ilog2();
                last[n] = (w * 64 + b as usize + 1) as u8;
                n += 1;
                x ^= 1 << b;
            }
        }
        Self { first, last }
    }

    /// Whether every split has more than `t` edits (`every_split_exceeds`), from one count on the
    /// shifted diagonal `ew`; the base diagonal lies left of the split if `base_left`.
    fn every_split_exceeds(
        &self,
        ew: &[u64; 3],
        (m, ins): (usize, usize),
        t: usize,
        base_left: bool,
    ) -> bool {
        let Some(b_max) = m.checked_sub(ins + 4).filter(|&b| b >= 4) else {
            return true;
        };
        if base_left {
            let hi = usize::from(self.first[t]).min(b_max);
            hi < 4 || count_range_ones(ew, hi + ins, m) > t
        } else {
            let lo = usize::from(self.last[t]).saturating_sub(ins).max(4);
            lo > b_max || count_range_ones(ew, 0, lo) > t
        }
    }
}

fn eval_one_indel_pair(
    left: (i8, &PlanePair),
    right: (i8, &PlanePair),
    (m, base_errs, max_edits): (usize, usize, u8),
    best_cap: usize,
    (ends, base_left): (&BaseErrorEnds, bool),
) -> Option<(usize, GappedIndelHit)> {
    let (s_l, (ew_l, aw_l)) = left;
    let (s_r, (ew_r, aw_r)) = right;
    let delta = s_r.saturating_sub(s_l);
    let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
    // The checks below accept only `ed_sum <= t` (`t <= 24`, so `score` cannot saturate). If no
    // split keeps both the left prefix and the right suffix at `<= t` edits, none is accepted:
    // an exact early exit (it skips ~90 % of calls on 2x150 SR data).
    let t = (base_errs.checked_sub(2)?).min(m >> 3).min(best_cap);
    let t = t.min(usize::from(max_edits).checked_sub(1 + usize::from(delta.unsigned_abs() >> 3))?);
    let shifted = if base_left { ew_r } else { ew_l };
    let exceeds = ends.every_split_exceeds(shifted, (m, ins), t, base_left);
    debug_assert_eq!(exceeds, every_split_exceeds(ew_l, ew_r, (m, ins), t));
    if exceeds {
        return None;
    }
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
        GappedIndelHit {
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

fn solve_two_indels(
    read: &PackedRead2Bit,
    planes: &[PlanePair; 21],
    core: (usize, usize),
    limits: (usize, usize, u8, usize),
    diff_fn: &impl Fn(i8) -> PlanePair,
) -> Option<(usize, GappedIndelHit)> {
    let m = limits.0;
    let mut cands = [(0i8, 0usize); 3];
    let mut n_c = 0usize;
    if core.0 >= 6 && core.1 + 6 <= m && core.1 >= core.0 + 6 {
        cands[n_c] = (0, core.1);
        n_c += 1;
    }
    if core.1 + 12 <= m
        && let Some(mid) = pick_neighbor_mid(read, planes, core.1, true)
    {
        cands[n_c] = mid;
        n_c += 1;
    }
    if core.0 >= 12
        && let Some(mid) = pick_neighbor_mid(read, planes, core.0, false)
    {
        cands[n_c] = mid;
        n_c += 1;
    }
    let mut best: Option<(usize, GappedIndelHit)> = None;
    for &(s_1, m_r) in &cands[..n_c] {
        if let Some(cand) = eval_mid_two_indels(s_1, m_r, planes, limits, diff_fn)
            && best.is_none_or(|(b_ed, b_h)| (cand.0, cand.1.core_edits) < (b_ed, b_h.core_edits))
        {
            best = Some(cand);
        }
    }
    best
}

fn pick_neighbor_mid(
    read: &PackedRead2Bit,
    planes: &[PlanePair; 21],
    bound: usize,
    is_right: bool,
) -> Option<(i8, usize)> {
    let m = usize::from(read.len);
    let anchor = if is_right {
        (bound + 8).min(m.saturating_sub(5))
    } else {
        bound.saturating_sub(8)
    };
    let mut best: Option<(usize, i8, usize)> = None;
    for mag in 1..=10i8 {
        for s_1 in [-mag, mag] {
            let (ew_1, _) = &planes[usize::try_from(s_1 + 10).unwrap_or(10)];
            let (ml, mr) = find_xdrop_core(ew_1, &read.hq_mask, m, anchor);
            let span = if is_right {
                mr.saturating_sub(bound.max(ml))
            } else {
                bound.min(mr).saturating_sub(ml)
            };
            let m_r = if is_right { mr } else { bound.max(mr) };
            if span >= 8 && m_r + 6 <= m && best.is_none_or(|(bs, _, _)| span > bs) {
                best = Some((span, s_1, m_r));
            }
        }
    }
    best.map(|(_, s_1, m_r)| (s_1, m_r))
}

fn eval_mid_two_indels(
    s_1: i8,
    m_r: usize,
    planes: &[PlanePair; 21],
    limits: (usize, usize, u8, usize),
    diff_fn: &impl Fn(i8) -> PlanePair,
) -> Option<(usize, GappedIndelHit)> {
    let (m, base_errs, max_edits, max_ed2) = limits;
    let (ew_1, aw_1) = &planes[usize::try_from(s_1 + 10).unwrap_or(10)];
    let (s_0, b1, delta1, ins1, p_0) =
        find_best_side_indel(planes, s_1, (0, m_r), (true, usize::MAX), diff_fn)?;
    let left_p0_ed = count_range_ones(&p_0.0, 0, b1);
    let right_cap = max_ed2.checked_sub(left_p0_ed)?;
    let (s_2, b2, delta2, ins2, p_2) =
        find_best_side_indel(planes, s_1, (b1 + ins1, m), (false, right_cap), diff_fn)?;
    if b2 < b1 + ins1 + 6 {
        return None;
    }
    let ed_total =
        left_p0_ed + count_range_ones(ew_1, b1 + ins1, b2) + count_range_ones(&p_2.0, b2 + ins2, m);
    if ed_total + 3 > base_errs || ed_total * 8 > m {
        return None;
    }
    let indel_bp = delta1.unsigned_abs().saturating_add(delta2.unsigned_abs());
    let ed_u8 = u8::try_from(ed_total).unwrap_or(u8::MAX);
    let score = ed_u8.saturating_add(2 + (indel_bp >> 3));
    if score > max_edits {
        return None;
    }
    let (b1_u8, b2_u8) = (u8::try_from(b1).ok()?, u8::try_from(b2).ok()?);
    let alts = count_range_ones(&p_0.1, 0, b1)
        + count_range_ones(aw_1, b1 + ins1, b2)
        + count_range_ones(&p_2.1, b2 + ins2, m);
    Some((
        ed_total,
        GappedIndelHit {
            left_shift: s_0,
            right_shift: s_2,
            indel1: (b1_u8, delta1),
            indel2: Some((b2_u8, delta2)),
            score,
            core_edits: ed_u8.saturating_add(indel_bp),
            alt_matches: u8::try_from(alts).unwrap_or(0),
        },
    ))
}

fn find_best_side_indel(
    planes: &[PlanePair; 21],
    s_1: i8,
    range: (usize, usize),
    (is_left, max_ed): (bool, usize),
    diff_fn: &impl Fn(i8) -> PlanePair,
) -> Option<(i8, usize, i8, usize, PlanePair)> {
    let (ew_1, _) = &planes[usize::try_from(s_1 + 10).unwrap_or(10)];
    let mut best: Option<(usize, u8, i8, usize, i8, usize, PlanePair)> = None;
    for mag in 1..=10i8 {
        for delta in [-mag, mag] {
            let s_o = if is_left {
                s_1.saturating_sub(delta)
            } else {
                s_1.saturating_add(delta)
            };
            let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
            let p_o = get_plane(planes, s_o, diff_fn);
            let (ew_l, ew_r) = if is_left {
                (&p_o.0, ew_1)
            } else {
                (ew_1, &p_o.0)
            };
            let cap = best.map_or(max_ed, |cur| max_ed.min(cur.0.saturating_sub(1)));
            if cap < usize::MAX && every_range_split_exceeds(ew_l, ew_r, range, ins, cap) {
                continue;
            }
            if let Some((b, ed)) = best_range_indel_split(ew_l, ew_r, range, ins)
                && ed <= max_ed
                && best.is_none_or(|cur| (ed, mag.unsigned_abs()) < (cur.0, cur.1))
            {
                best = Some((ed, mag.unsigned_abs(), s_o, b, delta, ins, p_o));
                if ed == 0 {
                    break;
                }
            }
        }
        if best.is_some_and(|cur| cur.0 == 0) {
            break;
        }
    }
    best.map(|(_, _, s_o, b, delta, ins, p_o)| (s_o, b, delta, ins, p_o))
}

#[inline]
fn get_plane(planes: &[PlanePair; 21], shift: i8, diff_fn: &impl Fn(i8) -> PlanePair) -> PlanePair {
    if (-10..=10).contains(&shift) {
        planes[usize::try_from(shift + 10).unwrap_or(10)]
    } else {
        diff_fn(shift)
    }
}
