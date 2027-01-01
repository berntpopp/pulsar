//! Banded global affine-ish alignment of a long read's core against its spliced reference
//! (`+2` match, `-4` mismatch, `-6` gap open, `-2` gap extend), returning per-column ops
//! (`0` diagonal, `1` insertion, `2` deletion).

use std::cell::RefCell;

use crate::aligner_long_cand::local_window_anchors;
use crate::aligner_long_nw_simd::run_rows_score;

/// Band-edge sentinel score (below every reachable DP cell, well above `i32::MIN / 2`).
pub(crate) const NEG_INF: i32 = -1 << 29;

/// Reusable per-thread DP buffers across reads (capped at [`MAX_RETAINED_TB_BYTES`]).
#[derive(Default)]
pub(crate) struct NwScratch {
    pub(crate) qm: Vec<u8>,
    pub(crate) tm: Vec<u8>,
    pub(crate) prev_dp: Vec<i32>,
    pub(crate) curr_dp: Vec<i32>,
    pub(crate) prev_dp_i16: Vec<i16>,
    pub(crate) curr_dp_i16: Vec<i16>,
    pub(crate) tb: Vec<u8>,
    pub(crate) c_los: Vec<usize>,
    /// Final score at or below which the fill stops early (see [`lost_cause`]); `None`: never.
    pub(crate) floor: Option<i32>,
}

/// Cap retained `tb` buffer per worker thread so giant outlier reads do not pin RAM.
const MAX_RETAINED_TB_BYTES: usize = 4 << 20;

thread_local! {
    static NW_SCRATCH: RefCell<NwScratch> = RefCell::new(NwScratch::default());
}

/// Align `qm` to `tm` in a band around the main diagonal; adds the end score to `dp_score`.
pub(crate) fn banded_spliced_nw(qm: &[u8], tm: &[u8], dp_score: &mut i32) -> Vec<u8> {
    let (rows, cols) = (qm.len(), tm.len());
    if rows == 0 || cols == 0 {
        *dp_score -= 4 + 2 * i32::try_from(rows + cols).unwrap_or(0);
        return vec![if rows > 0 { 1u8 } else { 2u8 }; rows + cols];
    }
    if rows == cols
        && let Some(ops) = try_diag_fast_path(qm, tm, dp_score)
    {
        return ops;
    }
    if traceback_cells(rows, cols) > MAX_TB_CELLS {
        return split_spliced_nw(qm, tm, dp_score);
    }
    NW_SCRATCH.with(|cell| {
        let mut s = cell.borrow_mut();
        banded_spliced_nw_with_scratch(qm, tm, dp_score, &mut s)
    })
}

/// Largest traceback (one byte per band cell) of a single DP. Reads up to ~100 kb of a few percent
/// error stay below it; ultra-long reads, whose band widens with `|rows - cols|`, are split.
const MAX_TB_CELLS: usize = 128 << 20;

fn band_width(rows: usize, cols: usize) -> usize {
    (rows.abs_diff(cols) + 64).max(128).min(cols + 1)
}

fn traceback_cells(rows: usize, cols: usize) -> usize {
    (rows + 1).saturating_mul((2 * band_width(rows, cols) + 3).min(cols + 3))
}

/// Align an over-long pair piecewise: cut it at an exact match near the middle of the read and
/// align both halves (whose bands are narrower). A pair without such a match in five places is
/// unrelated sequence and becomes one insertion plus one deletion, so no read can exhaust memory.
fn split_spliced_nw(qm: &[u8], tm: &[u8], dp_score: &mut i32) -> Vec<u8> {
    let (rows, cols) = (qm.len(), tm.len());
    let Some((r, c)) = find_split_point(qm, tm) else {
        *dp_score -= 8 + 2 * i32::try_from(rows + cols).unwrap_or(0);
        return [vec![1u8; rows], vec![2u8; cols]].concat();
    };
    let mut ops = banded_spliced_nw(&qm[..r], &tm[..c], dp_score);
    ops.extend(banded_spliced_nw(&qm[r..], &tm[c..], dp_score));
    ops
}

/// Middle of the longest corroborated exact run between a slice of `qm` and the band of `tm`
/// around it, trying the read's middle first.
fn find_split_point(qm: &[u8], tm: &[u8]) -> Option<(usize, usize)> {
    const SLICE: usize = 4_096;
    let (rows, cols) = (qm.len(), tm.len());
    let band = band_width(rows, cols);
    [4usize, 3, 5, 2, 6].iter().find_map(|&k| {
        let q_lo = (rows >> 3) * k;
        let read = &qm[q_lo..(q_lo + SLICE).min(rows)];
        #[expect(clippy::integer_division, reason = "band center interpolation")]
        let center = q_lo * cols / rows;
        let t_lo = u32::try_from(center.saturating_sub(band)).ok()?;
        let t_hi = u32::try_from((center + band + SLICE).min(cols)).ok()?;
        let run = local_window_anchors(tm, read, (t_lo, t_hi))
            .into_iter()
            .max_by_key(|a| (a.len, std::cmp::Reverse(a.r_pos)))?;
        let mid = usize::from(run.len >> 1);
        Some((q_lo + run.r_pos as usize + mid, run.g_pos as usize + mid))
    })
}

/// Equal-length indel-free fast path (`#375`): any gapped path on `rows == cols` opens at least
/// one insertion and one deletion (`<= 2L - 14`), so an all-diagonal path with `m <= 2` mismatches
/// (`2L - 6m >= 2L - 12`) is strictly the unique global optimum.
fn try_diag_fast_path(qm: &[u8], tm: &[u8], dp_score: &mut i32) -> Option<Vec<u8>> {
    let mut mm = 0u32;
    for (&q, &t) in qm.iter().zip(tm) {
        if !q.eq_ignore_ascii_case(&t) {
            mm += 1;
            if mm > 2 {
                return None;
            }
        }
    }
    *dp_score += 2 * i32::try_from(qm.len()).unwrap_or(0) - 6 * mm.cast_signed();
    Some(vec![0u8; qm.len()])
}

fn banded_spliced_nw_with_scratch(
    qm_in: &[u8],
    tm_in: &[u8],
    dp_score: &mut i32,
    s: &mut NwScratch,
) -> Vec<u8> {
    let (rows, cols) = (qm_in.len(), tm_in.len());
    // Case folded once: `a.eq_ignore_ascii_case(b)` is `a.to_ascii_uppercase() == b.to_ascii_uppercase()`.
    s.qm.clear();
    s.qm.extend(qm_in.iter().map(u8::to_ascii_uppercase));
    s.tm.clear();
    s.tm.extend(tm_in.iter().map(u8::to_ascii_uppercase));
    let (wide, skew) = (band_width(rows, cols), rows.abs_diff(cols));
    let best = 2 * (to_i32(rows.min(cols)) - to_i32(skew));
    let mut margin = NARROW_MARGIN;
    let (score, b_stride) = loop {
        // Rounded up: a row is then whole 16-lane chunks and one cell.
        let band = ((skew + margin + 7) & !7).min(wide);
        // A path that leaves the band has more than `band - skew` inserted and deleted bases beyond
        // the `skew` ones of every path. A cell that differs from the wide band's depends on such a
        // path, so above this score the whole traceback is that of the wide band.
        let limit = best - 6 * to_i32(band.saturating_sub(skew) + 1);
        s.floor = (band < wide).then_some(limit);
        let b_stride = (2 * band + 3).min(cols + 3);
        let score = fill_band(s, band, b_stride);
        if band == wide || score > limit {
            break (score, b_stride);
        }
        margin = usize::try_from((best - score) >> 2).unwrap_or(wide);
        if 2 * margin > wide {
            margin = wide; // little to save, and a second failure would cost a third pass
        }
    };
    *dp_score += score;
    let ops = trace_spliced_nw_ops((rows, cols), (&s.tb, &s.c_los, b_stride));
    if s.tb.capacity() > MAX_RETAINED_TB_BYTES {
        s.tb.clear();
        s.tb.shrink_to(MAX_RETAINED_TB_BYTES);
    }
    ops
}

/// Band half-width beyond `|rows - cols|` tried first; enough for reads that lose less than 150
/// points to errors.
const NARROW_MARGIN: usize = 24;

fn to_i32(n: usize) -> i32 {
    i32::try_from(n).unwrap_or(i32::MAX >> 4)
}

/// Fill the DP in `band` and return the end score (an estimate `<= s.floor` if it stopped early).
fn fill_band(s: &mut NwScratch, band: usize, b_stride: usize) -> i32 {
    let (rows, cols) = (s.qm.len(), s.tm.len());
    let tb_len = (rows + 1) * b_stride;
    if s.tb.len() < tb_len {
        s.tb.resize(tb_len, 0);
    }
    s.tb[..b_stride].fill(0);
    s.c_los.clear();
    s.c_los.resize(rows + 1, 0);
    s.tb[1..=cols.min(band)].fill(2);
    run_rows_score(s, band, b_stride)
}

/// Every 32 rows from row 64 on: the end score if the rest of the read has as many errors as the
/// rows so far, whose best score is `row_max`, if that is not above `floor`. A wrong guess costs a
/// second fill, never the result.
pub(crate) fn lost_cause(
    floor: Option<i32>,
    (r, rows): (usize, usize),
    row_max: impl FnOnce() -> Option<i32>,
) -> Option<i32> {
    let floor = floor.filter(|_| r >= 64 && r.trailing_zeros() >= 5)?;
    let (done, all) = (to_i32(r), to_i32(rows));
    #[expect(clippy::integer_division, reason = "estimate")]
    let per_32_rows = (2 * done - row_max()?) * 32 / done;
    let score = 2 * all - per_32_rows.saturating_mul(all >> 5);
    (score <= floor).then_some(score)
}

/// Shared row loop inlined into both the hoisted AVX2 runner and the scalar fallback.
#[expect(
    clippy::inline_always,
    reason = "inlined into AVX2 target_feature runner to hoist CPU dispatch"
)]
#[inline(always)]
pub(crate) fn run_nw_rows(
    s: &mut NwScratch,
    band: usize,
    b_stride: usize,
    mut on_row: impl FnMut(&Row, (&[i32], &mut [i32]), (&[u8], &mut [u8]), (&[u8], usize)),
) {
    let (rows, cols) = (s.qm.len(), s.tm.len());
    let mut prev_hi = cols.min(band);
    for r in 1..=rows {
        #[expect(clippy::integer_division, reason = "band center interpolation")]
        let center = (r * cols) / rows;
        let (c_lo, c_hi) = (center.saturating_sub(band), (center + band).min(cols));
        if c_lo > c_hi {
            break;
        }
        s.c_los[r] = c_lo;
        // Left sentinel for the deletion pass and the next row's diagonal.
        s.curr_dp[c_lo.saturating_sub(1)] = NEG_INF;
        let (prev_rows, row_tb) = s.tb.split_at_mut(r * b_stride);
        let (prev_tb, row_tb) = (&prev_rows[(r - 1) * b_stride..], &mut row_tb[..b_stride]);
        if c_lo == 0 {
            (s.curr_dp[0], row_tb[0]) = (-4 - 2 * i32::try_from(r).unwrap_or(0), 1);
        }
        let row = Row {
            q: s.qm[r - 1],
            prefer_ins: r < 3 || s.qm[r - 1] != s.qm[r - 3],
            prev_lo: s.c_los[r - 1],
            prev_hi,
            c_lo,
        };
        on_row(
            &row,
            (&s.prev_dp, &mut s.curr_dp),
            (prev_tb, row_tb),
            (&s.tm, c_hi),
        );
        let row_max = || s.curr_dp[c_lo..=c_hi].iter().max().copied();
        if let Some(score) = lost_cause(s.floor, (r, rows), row_max) {
            s.prev_dp[cols] = score;
            return;
        }
        prev_hi = c_hi;
        std::mem::swap(&mut s.prev_dp, &mut s.curr_dp);
    }
}

pub(crate) struct Row {
    pub(crate) q: u8,
    pub(crate) prefer_ins: bool,
    pub(crate) prev_lo: usize,
    pub(crate) prev_hi: usize,
    pub(crate) c_lo: usize,
}

/// Scalar reference for one NW row: diagonal/insertion pass followed by left-to-right deletions.
pub(crate) fn fill_row_scalar(
    row: &Row,
    (prev_dp, curr_dp): (&[i32], &mut [i32]),
    (prev_tb, row_tb): (&[u8], &mut [u8]),
    (tm, c_hi): (&[u8], usize),
) {
    let c0 = row.c_lo.max(1);
    let tb_end = (c_hi + 1)
        .min(row.prev_lo + prev_tb.len())
        .min(row.prev_hi + 1)
        .max(c0);
    let ins_ops = prev_tb.get(c0.saturating_sub(row.prev_lo)..tb_end.saturating_sub(row.prev_lo));
    let row_tb = &mut row_tb[..=c_hi - row.c_lo];
    let cells = (c0..c_hi + 1, c0 - row.c_lo);
    diag_or_ins(
        row,
        (prev_dp, &mut *curr_dp, &mut *row_tb),
        tm,
        cells,
        ins_ops.unwrap_or(&[]),
    );
    apply_deletions(&mut curr_dp[..=c_hi], row_tb, (c0, row.c_lo), false);
}

/// Best of diagonal and insertion for cells `range` (`tb_off` = `range.start - c_lo`); a cell
/// extends an insertion when its `ins_ops` entry is `1` (`ins_ops` empty: never).
#[inline]
pub(crate) fn diag_or_ins(
    row: &Row,
    (prev_dp, curr_dp, row_tb): (&[i32], &mut [i32], &mut [u8]),
    tm: &[u8],
    (range, tb_off): (std::ops::Range<usize>, usize),
    ins_ops: &[u8],
) {
    let (lo, hi) = (range.start, range.end);
    let n = hi - lo;
    let (v, dirs) = (&mut curr_dp[lo..hi], &mut row_tb[tb_off..tb_off + n]);
    let (diag, up, t) = (
        &prev_dp[lo - 1..hi - 1],
        &prev_dp[lo..hi],
        &tm[lo - 1..hi - 1],
    );
    let pick = |i: usize, was_ins: bool| {
        let sub = diag[i] + if row.q == t[i] { 2 } else { -4 };
        let ins = up[i] - if was_ins { 2 } else { 6 };
        let take_ins = ins > sub || (ins == sub && (was_ins || row.prefer_ins));
        if take_ins { (ins, 1) } else { (sub, 0) }
    };
    let k = ins_ops.len().min(n);
    for (i, &op) in ins_ops[..k].iter().enumerate() {
        (v[i], dirs[i]) = pick(i, op == 1);
    }
    for i in k..n {
        (v[i], dirs[i]) = pick(i, false);
    }
}

/// Deletions from the left: an opening one (`-6`) wins only when strictly better than the
/// cell's diagonal/insertion pick; an extending one (`-2`) also wins a tie with a diagonal.
/// Cells from `c` on; `extend`: cell `c - 1` is a deletion. Also the SIMD scan's oracle.
#[inline]
pub(crate) fn apply_deletions(
    curr_dp: &mut [i32],
    row_tb: &mut [u8],
    (mut c, c_lo): (usize, usize),
    mut extend: bool,
) {
    while c < curr_dp.len() {
        let mut del = curr_dp[c - 1] - if extend { 2 } else { 6 };
        while del > curr_dp[c] || (extend && del == curr_dp[c] && row_tb[c - c_lo] == 0) {
            (curr_dp[c], row_tb[c - c_lo]) = (del, 2);
            (c, del, extend) = (c + 1, del - 2, true);
            if c == curr_dp.len() {
                return;
            }
        }
        (c, extend) = (c + 1, false);
    }
}

pub(crate) fn trace_spliced_nw_ops(
    (mut r, mut c): (usize, usize),
    (tb, c_los, b_stride): (&[u8], &[usize], usize),
) -> Vec<u8> {
    let mut ops = Vec::with_capacity(r + c);
    while r > 0 || c > 0 {
        let dir = if r == 0 || (c > c_los[r] && c - c_los[r] >= b_stride) {
            2
        } else if c == 0 || c < c_los[r] {
            1
        } else {
            tb[r * b_stride + (c - c_los[r])]
        };
        ops.push(dir);
        (r, c) = (r - usize::from(dir != 2), c - usize::from(dir != 1));
    }
    ops.reverse();
    ops
}

/// Longest aligned stretch between two gaps that [`merge_split_gaps`] moves.
const MAX_SPLIT: usize = 16;

/// Join two deletions, or two insertions, that a short aligned stretch separates, where its bases
/// fit no worse around one joined gap. The DP keeps one state per cell, so a cell with a better
/// diagonal ends a gap (`-6 -2`) that a later gap has to open again (`-6 -6`).
pub(crate) fn merge_split_gaps(qm: &[u8], tm: &[u8], ops: &mut [u8], dp_score: &mut i32) {
    let run = |ops: &[u8], i: usize, op: u8| ops[i..].iter().take_while(|&&o| o == op).count();
    let (mut i, mut r, mut c) = (0usize, 0usize, 0usize);
    while i < ops.len() {
        let op = ops[i];
        let len1 = run(ops, i, op);
        let mid = if op == 0 { 0 } else { run(ops, i + len1, 0) };
        let len2 = if mid == 0 {
            0
        } else {
            run(ops, i + len1 + mid, op)
        };
        if len2 > 0 && mid <= MAX_SPLIT {
            // Whether stretch base `k` is a mismatch with `gap` gap bases before it.
            let odd = |k: usize, gap: usize| {
                let (dr, dc) = if op == 1 { (gap, 0) } else { (0, gap) };
                i32::from(!qm[r + dr + k].eq_ignore_ascii_case(&tm[c + dc + k]))
            };
            let now: i32 = (0..mid).map(|k| odd(k, len1)).sum();
            // Mismatches with the first `n` stretch bases before the joined gap; fewest wins, then
            // the rightmost gap, as in the DP.
            let mut edits: i32 = (0..mid).map(|k| odd(k, len1 + len2)).sum();
            let mut best = (edits, 0);
            for k in 0..mid {
                edits += odd(k, 0) - odd(k, len1 + len2);
                if edits <= best.0 {
                    best = (edits, k + 1);
                }
            }
            if best.0 <= now {
                ops[i..i + len1 + mid + len2].fill(0);
                ops[i + best.1..i + best.1 + len1 + len2].fill(op);
                *dp_score += 4 + 6 * (now - best.0);
                continue; // the joined gap may meet the next one
            }
        }
        i += len1;
        r += if op == 2 { 0 } else { len1 };
        c += if op == 1 { 0 } else { len1 };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// The v0.21 cell loop (case folding and tie-break state recomputed per cell): the oracle.
    fn per_cell(qm: &[u8], tm: &[u8], dp_score: &mut i32) -> Vec<u8> {
        let (rows, cols) = (qm.len(), tm.len());
        if rows == 0 || cols == 0 || (rows == cols && qm.eq_ignore_ascii_case(tm)) {
            return banded_spliced_nw(qm, tm, dp_score);
        }
        let (band, neg_inf) = ((rows.abs_diff(cols) + 64).max(128).min(cols + 1), -1 << 29);
        let b_stride = (2 * band + 3).min(cols + 3);
        let (mut prev_dp, mut curr_dp) = (vec![neg_inf; cols + 1], vec![neg_inf; cols + 1]);
        let (mut tb, mut c_los) = (vec![0u8; (rows + 1) * b_stride], vec![0usize; rows + 1]);
        prev_dp[0] = 0;
        for c in 1..=cols.min(band) {
            (prev_dp[c], tb[c]) = (-4 - 2 * i32::try_from(c).unwrap_or(0), 2);
        }
        for r in 1..=rows {
            #[expect(clippy::integer_division, reason = "band center interpolation")]
            let center = (r * cols) / rows;
            let (c_lo, c_hi) = (center.saturating_sub(band), (center + band).min(cols));
            if c_lo > c_hi {
                break;
            }
            c_los[r] = c_lo;
            curr_dp[c_lo.saturating_sub(1)..=c_hi].fill(neg_inf);
            let (row_off, prev_lo) = (r * b_stride, c_los[r - 1]);
            if c_lo == 0 {
                (curr_dp[0], tb[row_off]) = (-4 - 2 * i32::try_from(r).unwrap_or(0), 1);
            }
            for c in c_lo.max(1)..=c_hi {
                let eq = qm[r - 1].eq_ignore_ascii_case(&tm[c - 1]);
                let sub = prev_dp[c - 1] + if eq { 2 } else { -4 };
                let was_ins = c >= prev_lo
                    && c - prev_lo < b_stride
                    && tb[(r - 1) * b_stride + c - prev_lo] == 1;
                let ins = prev_dp[c] - if was_ins { 2 } else { 6 };
                let was_del = c > c_lo && tb[row_off + c - 1 - c_lo] == 2;
                let del = curr_dp[c - 1] - if was_del { 2 } else { 6 };
                let prefer_ins = was_ins || r < 3 || !qm[r - 1].eq_ignore_ascii_case(&qm[r - 3]);
                (curr_dp[c], tb[row_off + c - c_lo]) =
                    if ins >= del && (ins > sub || (ins == sub && prefer_ins)) {
                        (ins, 1)
                    } else if sub > del || (sub == del && !was_del) {
                        (sub, 0)
                    } else {
                        (del, 2)
                    };
            }
            std::mem::swap(&mut prev_dp, &mut curr_dp);
        }
        *dp_score += prev_dp[cols];
        trace_spliced_nw_ops((rows, cols), (&tb, &c_los, b_stride))
    }

    /// `t` with random substitutions, indels and case flips (`N`s too), as a noisy read.
    fn mutate(rng: &mut ChaCha8Rng, t: &[u8], rate: u32) -> Vec<u8> {
        let mut q = Vec::with_capacity(t.len() + 16);
        for &b in t {
            match rng.gen_range(0..1000) {
                x if x < rate => q.push(b"ACGTN"[rng.gen_range(0..5)]),
                x if x < 2 * rate => {}
                x if x < 3 * rate => q.extend([b, b"ACGT"[rng.gen_range(0..4)]]),
                _ => q.push(b),
            }
        }
        for b in &mut q {
            if rng.gen_bool(0.05) {
                *b = b.to_ascii_lowercase();
            }
        }
        q
    }

    /// A target and read pair: random, noisy copy, spliced (an "intron" of the target missing
    /// from the read, or extra sequence in the read), or tie-heavy repeats.
    fn fuzz_case(rng: &mut ChaCha8Rng, i: usize) -> (Vec<u8>, Vec<u8>) {
        let n = rng.gen_range(1..[40, 400, 1500][i % 3]);
        let alphabet: &[u8] = if i % 4 == 3 { b"ACac" } else { b"ACGTacgtN" };
        let tgt: Vec<u8> = (0..n)
            .map(|_| alphabet[rng.gen_range(0..alphabet.len())])
            .collect();
        let rate = rng.gen_range(0..150);
        let read = match rng.gen_range(0..10) {
            0 => (0..rng.gen_range(1..n + 300))
                .map(|_| b"ACGT"[rng.gen_range(0..4)])
                .collect(),
            1 | 2 => {
                let (a, b) = (rng.gen_range(0..n), rng.gen_range(0..n));
                let (lo, hi) = (a.min(b), a.max(b));
                let mut spliced = tgt[..lo].to_vec();
                if rng.gen_bool(0.5) {
                    spliced.extend((0..hi - lo).map(|_| b"ACGT"[rng.gen_range(0..4)]));
                    spliced.extend_from_slice(&tgt[lo..]);
                } else {
                    spliced.extend_from_slice(&tgt[hi..]);
                }
                mutate(rng, &spliced, rate >> 2)
            }
            _ => mutate(rng, &tgt, rate),
        };
        (read, tgt)
    }

    #[test]
    fn row_loop_matches_the_per_cell_loop() {
        let mut rng = ChaCha8Rng::seed_from_u64(31);
        for i in 0..800 {
            let (read, tgt) = fuzz_case(&mut rng, i);
            let mut score = rng.gen_range(-50..50);
            let mut oracle = score;
            let ops = banded_spliced_nw(&read, &tgt, &mut score);
            assert_eq!(ops, per_cell(&read, &tgt, &mut oracle), "case {i}");
            assert_eq!(score, oracle, "case {i}");
        }
    }

    /// Two copies of a repeat, where the path between them leaves the narrow band and ties with the best
    /// one inside it. The limit has 8 points to spare: lowered by 9, this read gets the other path.
    #[test]
    fn narrow_band_matches_the_full_band_in_repeats() {
        let read = b"AGGGTTGCCCCGTCATCGCTGGGTTAGGGTTGCCCCGTCATCGCTGGGTTACGGTTGCCCGCTAATGTCTTTGTTAAGAATGGCTGATGATGACTCTACGTAGCATGGTT";
        let tgt = b"AGGGTTGCCCCGTCATCGCTGGGTTACGGTTGCCCGCTAATGTCTTTGTTAAGAATGGCTGATGATGACTCTACGTAGCATGGTTGTTGATTACTCTACGTAGCATCCTT";
        let (mut score, mut oracle) = (0, 0);
        let ops = banded_spliced_nw(read, tgt, &mut score);
        assert_eq!(ops, per_cell(read, tgt, &mut oracle));
        assert_eq!(score, oracle);
    }

    /// Joining split gaps keeps a valid alignment, and the score it adds is the score it gains.
    #[test]
    fn split_gaps_are_joined_where_that_scores_better() {
        let score_of = |q: &[u8], t: &[u8], ops: &[u8]| {
            let (mut r, mut c, mut last, mut sc) = (0usize, 0usize, 0u8, 0i32);
            for &op in ops {
                sc += match op {
                    0 if q[r].eq_ignore_ascii_case(&t[c]) => 2,
                    0 => -4,
                    _ if op == last => -2,
                    _ => -6,
                };
                (r, c, last) = (r + usize::from(op != 2), c + usize::from(op != 1), op);
            }
            assert_eq!((r, c), (q.len(), t.len()));
            sc
        };
        // A clean 4-base deletion `AACTT>A`, which the DP splits into `1D2M3D`.
        let (t, q) = (
            b"GTCTGTATAAACGTAACTTCTCACATCCG",
            b"GTCTGTATAAACGTACTCACATCCG",
        );
        let mut score = 0;
        let mut ops = banded_spliced_nw(q, t, &mut score);
        merge_split_gaps(q, t, &mut ops, &mut score);
        assert_eq!(ops.chunk_by(|a, b| a == b).count(), 3, "{ops:?}");
        assert_eq!(score, 2 * 25 - 12);
        let mut rng = ChaCha8Rng::seed_from_u64(77);
        let mut n_joined = 0;
        for i in 0..800 {
            let (q, t) = fuzz_case(&mut rng, i);
            let mut ops = banded_spliced_nw(&q, &t, &mut score);
            let (before, mut gain) = (score_of(&q, &t, &ops), 0);
            merge_split_gaps(&q, &t, &mut ops, &mut gain);
            assert_eq!(score_of(&q, &t, &ops), before + gain, "case {i}");
            n_joined += usize::from(gain > 0);
        }
        assert!(n_joined > 100, "{n_joined}");
    }

    /// LR-7: a pair whose traceback would exceed the cap is split at exact matches; the result must
    /// consume both sequences and score close to the single DP. Unrelated sequence must not abort.
    #[test]
    fn oversized_pair_is_split_and_stays_a_valid_alignment() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let tgt: Vec<u8> = (0..60_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        let mut read = mutate(&mut rng, &tgt, 25);
        for at in [50_000, 30_000, 10_000] {
            read.drain(at..at + 700);
        }
        assert!(traceback_cells(read.len(), tgt.len()) > MAX_TB_CELLS);
        let score_of = |ops: &[u8]| {
            let (mut r, mut c, mut last, mut sc) = (0usize, 0usize, 0u8, 0i32);
            for &op in ops {
                sc += match op {
                    0 if read[r].eq_ignore_ascii_case(&tgt[c]) => 2,
                    0 => -4,
                    _ if op == last => -2,
                    _ => -6,
                };
                (r, c, last) = (r + usize::from(op != 2), c + usize::from(op != 1), op);
            }
            assert_eq!((r, c), (read.len(), tgt.len()));
            sc
        };
        let (mut split, mut full) = (0, 0);
        let ops = banded_spliced_nw(&read, &tgt, &mut split);
        let one = banded_spliced_nw_with_scratch(&read, &tgt, &mut full, &mut NwScratch::default());
        assert!(score_of(&ops) >= score_of(&one) - 50, "{split} vs {full}");
        assert!(split.abs_diff(full) <= 50, "{split} vs {full}");
        // Nothing in common: one insertion and one deletion.
        let junk: Vec<u8> = (0..60_000).map(|_| b"AC"[rng.gen_range(0..2)]).collect();
        let other = vec![b'G'; 57_000];
        let ops = banded_spliced_nw(&junk, &other, &mut split);
        assert_eq!(ops, [vec![1u8; 60_000], vec![2u8; 57_000]].concat());
    }

    #[test]
    fn diag_fast_path_matches_full_dp_up_to_two_mismatches() {
        let mut rng = ChaCha8Rng::seed_from_u64(375);
        for n in [1usize, 2, 3, 5, 16, 64, 250] {
            for mm in 0..=4usize {
                for rep in 0..25 {
                    let tgt: Vec<u8> = (0..n).map(|_| b"ACGTacgt"[rng.gen_range(0..8)]).collect();
                    let mut q = tgt.clone();
                    for _ in 0..mm {
                        let p = rng.gen_range(0..n);
                        q[p] = match q[p].to_ascii_uppercase() {
                            b'A' => b'C',
                            b'C' => b'G',
                            b'G' => b'T',
                            _ => b'A',
                        };
                    }
                    let (mut s_fast, mut s_ref) = (0i32, 0i32);
                    let ops = banded_spliced_nw(&q, &tgt, &mut s_fast);
                    let want = per_cell(&q, &tgt, &mut s_ref);
                    assert_eq!(ops, want, "n={n} mm={mm} rep={rep}");
                    assert_eq!(s_fast, s_ref, "n={n} mm={mm} rep={rep}");
                }
            }
        }
    }

    #[test]
    fn empty_inputs_and_dirty_scratch_tb_match_oracle() {
        let mut sc = 0i32;
        assert_eq!(banded_spliced_nw(b"", b"ACGT", &mut sc), vec![2, 2, 2, 2]);
        assert_eq!(sc, -12);
        sc = 0;
        assert_eq!(banded_spliced_nw(b"ACG", b"", &mut sc), vec![1, 1, 1]);
        assert_eq!(sc, -10);
        // Pre-fill scratch traceback buffer with 0xFF garbage to prove no stale cell is read.
        let mut s = NwScratch {
            tb: vec![0xFF; 1 << 18],
            ..Default::default()
        };
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        for i in 0..40 {
            let (read, tgt) = fuzz_case(&mut rng, i);
            let (mut s_got, mut s_ref) = (0, 0);
            let got = banded_spliced_nw_with_scratch(&read, &tgt, &mut s_got, &mut s);
            let want = per_cell(&read, &tgt, &mut s_ref);
            assert_eq!((got, s_got), (want, s_ref), "dirty scratch case {i}");
        }
    }

    /// Micro-benchmark (`cargo test --release -p pulsar-core --lib nw_ns_per_cell -- --ignored
    /// --nocapture`): 1.5 kb noisy reads, approximate ns per band cell.
    #[test]
    #[ignore = "timing only"]
    fn nw_ns_per_cell() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let cases: Vec<(Vec<u8>, Vec<u8>)> = (0..300)
            .map(|_| {
                let tgt: Vec<u8> = (0..1500).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
                (mutate(&mut rng, &tgt, 30), tgt)
            })
            .collect();
        let cells: usize = cases
            .iter()
            .map(|(q, t)| q.len() * (2 * (q.len().abs_diff(t.len()) + 64).max(128) + 1))
            .sum();
        let (mut best, mut sink) = (f64::MAX, 0i32);
        for _ in 0..5 {
            let start = std::time::Instant::now();
            for (q, t) in &cases {
                sink += i32::from(banded_spliced_nw(q, t, &mut sink)[0]);
            }
            best = best.min(start.elapsed().as_secs_f64());
        }
        #[expect(clippy::cast_precision_loss, reason = "timing report")]
        let ns = best * 1e9 / cells as f64;
        println!("banded_spliced_nw: {ns:.3} ns/cell ({cells} cells, sink {sink})");
    }
}
