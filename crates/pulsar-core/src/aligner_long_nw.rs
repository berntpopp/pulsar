//! Banded global affine-ish alignment of a long read's core against its spliced reference
//! (`+2` match, `-4` mismatch, `-6` gap open, `-2` gap extend), returning per-column ops
//! (`0` diagonal, `1` insertion, `2` deletion).

/// Align `qm` to `tm` in a band around the main diagonal; adds the end score to `dp_score`.
pub(crate) fn banded_spliced_nw(qm: &[u8], tm: &[u8], dp_score: &mut i32) -> Vec<u8> {
    let (rows, cols) = (qm.len(), tm.len());
    if rows == 0 || cols == 0 {
        *dp_score -= 4 + 2 * i32::try_from(rows + cols).unwrap_or(0);
        return vec![if rows > 0 { 1u8 } else { 2u8 }; rows + cols];
    }
    if rows == cols && qm.eq_ignore_ascii_case(tm) {
        *dp_score += 2 * i32::try_from(rows).unwrap_or(0);
        return vec![0u8; rows];
    }
    // Case folded once: `a.eq_ignore_ascii_case(b)` is `a.to_ascii_uppercase() == b.to_ascii_uppercase()`.
    let (qm, tm) = (qm.to_ascii_uppercase(), tm.to_ascii_uppercase());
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
        let (prev_rows, row_tb) = tb.split_at_mut(r * b_stride);
        let (prev_tb, row_tb) = (&prev_rows[(r - 1) * b_stride..], &mut row_tb[..b_stride]);
        if c_lo == 0 {
            (curr_dp[0], row_tb[0]) = (-4 - 2 * i32::try_from(r).unwrap_or(0), 1);
        }
        // Row constants of the insertion tie-break, and the left cell carried in registers.
        let row = Row {
            q: qm[r - 1],
            prefer_ins: r < 3 || qm[r - 1] != qm[r - 3],
            prev_lo: c_los[r - 1],
            c_lo,
        };
        fill_row(
            &row,
            (&prev_dp, &mut curr_dp),
            (prev_tb, row_tb),
            (&tm, c_hi),
        );
        std::mem::swap(&mut prev_dp, &mut curr_dp);
    }
    *dp_score += prev_dp[cols];
    trace_spliced_nw_ops((rows, cols), (&tb, &c_los, b_stride))
}

struct Row {
    q: u8,
    prefer_ins: bool,
    prev_lo: usize,
    c_lo: usize,
}

/// Cells `max(c_lo, 1)..=c_hi` of one row: on equal scores insertion beats a diagonal only when
/// extending an insertion or `prefer_ins`, and a diagonal beats a deletion unless it extends one.
fn fill_row(
    row: &Row,
    (prev_dp, curr_dp): (&[i32], &mut [i32]),
    (prev_tb, row_tb): (&[u8], &mut [u8]),
    (tm, c_hi): (&[u8], usize),
) {
    let (c0, b_stride) = (row.c_lo.max(1), prev_tb.len().min(row_tb.len()));
    let (mut left, mut was_del) = (curr_dp[c0 - 1], false); // cell c0 - 1 is never a deletion
    for c in c0..=c_hi {
        let sub = prev_dp[c - 1] + if row.q == tm[c - 1] { 2 } else { -4 };
        let was_ins =
            c >= row.prev_lo && c - row.prev_lo < b_stride && prev_tb[c - row.prev_lo] == 1;
        let ins = prev_dp[c] - if was_ins { 2 } else { 6 };
        let del = left - if was_del { 2 } else { 6 };
        let (v, dir) = if ins >= del && (ins > sub || (ins == sub && (was_ins || row.prefer_ins))) {
            (ins, 1)
        } else if sub > del || (sub == del && !was_del) {
            (sub, 0)
        } else {
            (del, 2)
        };
        (curr_dp[c], row_tb[c - row.c_lo]) = (v, dir);
        (left, was_del) = (v, dir == 2);
    }
}

fn trace_spliced_nw_ops(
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

    #[test]
    fn row_loop_matches_the_per_cell_loop() {
        let mut rng = ChaCha8Rng::seed_from_u64(31);
        for i in 0..400 {
            let n = rng.gen_range(1..[40, 400, 1500][i % 3]);
            let tgt: Vec<u8> = (0..n).map(|_| b"ACGTacgtN"[rng.gen_range(0..9)]).collect();
            let read = if rng.gen_bool(0.1) {
                (0..rng.gen_range(1..n + 300))
                    .map(|_| b"ACGT"[rng.gen_range(0..4)])
                    .collect()
            } else {
                let rate = rng.gen_range(0..150);
                mutate(&mut rng, &tgt, rate)
            };
            let mut score = rng.gen_range(-50..50);
            let mut oracle = score;
            let ops = banded_spliced_nw(&read, &tgt, &mut score);
            assert_eq!(ops, per_cell(&read, &tgt, &mut oracle), "case {i}");
            assert_eq!(score, oracle, "case {i}");
        }
    }
}
