//! Banded splice-aware alignment of the read between two long-read exon clusters.
//!
//! The idea of the minimap2 splice mode (Li 2018, *Bioinformatics* 34:3094): an affine-gap
//! alignment in which an intron is one extra jump whose cost depends on its donor / acceptor
//! motifs and annotation (and, between alternative exon structures, on `log2` of its length).
//! Here the read gap is aligned twice, forward from the upstream cluster along its diagonal and
//! backward from the downstream cluster along its diagonal; the best intron for a read split point
//! is the best donor of the forward rows plus the best acceptor of the backward rows, which is the
//! two-sided form of the intron state. Site scores are per strand and separable, so the search is
//! `O(read gap x band)`. An exon inside the gap (pseudoexon) is found by an iterative split: when
//! the single-intron alignment leaves read bases unexplained, exact local matches of the gap in
//! the intron place a middle exon whose two junctions are again aligned with this search.

use crate::aligner::IndexedChrom;
use crate::aligner_long_cand::local_window_runs;
use crate::aligner_long_chain::LongAnchor;
use crate::aligner_long_split::{
    Intron, diag, gap_exon_anchors, junction_prior, pick_intron, split_window, window_score,
};
use crate::splice_motif::canonical_motif_score;

const NEG: i32 = -(1 << 29);
const MIN_INTRON_BP: usize = 50;
/// Per-site score of an annotated donor or acceptor (the `ANNOT_SITE_BONUS` of the pair prior).
const SITE_ANNOTATED: i32 = 8;
/// Per-site penalties: half of the pair penalties for a minor / non-canonical motif.
const SITE_MINOR: i32 = 2;
const SITE_NONCANON: i32 = 5;
/// Read bases in a gap below which no middle exon is searched.
const PE_MIN_READ: u32 = 20;
/// Single-intron alignment score below a perfect one (match = 2/base) that triggers the search.
const PE_TRIGGER_DEFICIT: i32 = 24;
/// Shortest middle exon accepted.
const PE_MIN_LEN: u32 = 10;

/// Visit every row of a banded global Gotoh alignment of `query` against `target` (match +2,
/// mismatch -4, gap `-4 - 2 * len`), band `|j - i| <= band`: `on_row(i, lo, scores)` gets the best
/// scores of `query[..i]` against `target[..lo + k]` for `k` in `0..scores.len()`.
pub(crate) fn gotoh_rows(
    query: &[u8],
    target: &[u8],
    band: usize,
    mut on_row: impl FnMut(usize, usize, &[i32]),
) {
    let (rows, cols) = (query.len(), target.len());
    let gap = |len: usize| -4 - 2 * i32::try_from(len).unwrap_or(1 << 27);
    // `best[col]`: best score of the current row; `vert[col]`: best ending in a query-base gap.
    let (mut best, mut vert) = (vec![NEG; cols + 1], vec![NEG; cols + 1]);
    for (col, cell) in best.iter_mut().enumerate().take(band.min(cols) + 1) {
        *cell = if col == 0 { 0 } else { gap(col) };
    }
    on_row(0, 0, &best[..=band.min(cols)]);
    for row in 1..=rows {
        let (lo, hi) = (row.saturating_sub(band), (row + band).min(cols));
        if lo > hi {
            return;
        }
        // `diag` = H[row-1][col-1], `left` = H[row][col-1] (out of band left of `lo`).
        let mut diag = if lo == 0 { NEG } else { best[lo - 1] };
        let (mut left, mut horiz) = (NEG, NEG);
        if lo == 0 {
            (diag, best[0]) = (best[0], if row <= band { gap(row) } else { NEG });
            left = best[0];
        }
        for col in lo.max(1)..=hi {
            let up = best[col];
            vert[col] = (up - 6).max(vert[col] - 2);
            horiz = (left - 6).max(horiz - 2);
            let same = query[row - 1].eq_ignore_ascii_case(&target[col - 1]);
            let sub = diag + if same { 2 } else { -4 };
            diag = up;
            best[col] = sub.max(horiz).max(vert[col]);
            left = best[col];
        }
        if hi < cols {
            best[hi + 1..].fill(NEG);
        }
        on_row(row, lo, &best[lo..=hi]);
    }
}

/// Score-only global alignment banded to `|len(q) - len(t)| + 16` around the main diagonal (both
/// window ends sit on exact anchors).
pub(crate) fn global_affine_score(query: &[u8], target: &[u8]) -> i32 {
    let mut last = NEG;
    let band = query.len().abs_diff(target.len()) + 16;
    gotoh_rows(query, target, band, |row, lo, scores| {
        if row == query.len() {
            last = scores.get(target.len() - lo).copied().unwrap_or(NEG);
        }
    });
    last
}

/// Per row `i`, the best `H[i][j] + site[j][s]` and its `j`, for both strands `s`.
fn row_maxima(
    query: &[u8],
    target: &[u8],
    band: usize,
    site: &[[i32; 2]],
) -> Vec<[(i32, usize); 2]> {
    let mut out = vec![[(NEG, 0usize); 2]; query.len() + 1];
    gotoh_rows(query, target, band, |row, lo, scores| {
        for (k, &h) in scores.iter().enumerate() {
            for (s, cell) in out[row].iter_mut().enumerate() {
                let v = h + site.get(lo + k).map_or(NEG, |x| x[s]);
                if v > cell.0 {
                    *cell = (v, lo + k);
                }
            }
        }
    });
    out
}

fn annotated(v: &[Intron], p: u32) -> bool {
    v.get(v.partition_point(|x| x.0 < p))
        .is_some_and(|x| x.0 == p)
}

/// `[forward, reverse]` score of an intron starting at `d` (`GT` / `CT` canonical).
fn donor_site(chr: &IndexedChrom, d: usize) -> [i32; 2] {
    let Some(&[x, y]) = chr.ref_seq.get(d..d + 2) else {
        return [NEG; 2];
    };
    if u32::try_from(d).is_ok_and(|p| annotated(&chr.annotated_donors, p)) {
        return [SITE_ANNOTATED; 2];
    }
    let pen = |canon: bool, minor: bool| {
        -[SITE_NONCANON, SITE_MINOR, 0][usize::from(minor) + 2 * usize::from(canon)]
    };
    let (x, y) = (x | 0x20, y | 0x20);
    [
        pen(
            (x, y) == (b'g', b't'),
            matches!((x, y), (b'g', b'c') | (b'a', b't')),
        ),
        pen((x, y) == (b'c', b't'), (x, y) == (b'g', b't')),
    ]
}

/// `[forward, reverse]` score of an intron ending at `a` (`AG` / `AC` canonical).
fn acceptor_site(chr: &IndexedChrom, a: usize) -> [i32; 2] {
    let Some(&[x, y]) = a.checked_sub(2).and_then(|s| chr.ref_seq.get(s..a)) else {
        return [NEG; 2];
    };
    if u32::try_from(a).is_ok_and(|p| annotated(&chr.annotated_acceptors, p)) {
        return [SITE_ANNOTATED; 2];
    }
    let pen = |canon: bool, minor: bool| {
        -[SITE_NONCANON, SITE_MINOR, 0][usize::from(minor) + 2 * usize::from(canon)]
    };
    let (x, y) = (x | 0x20, y | 0x20);
    [
        pen((x, y) == (b'a', b'g'), (x, y) == (b'a', b'c')),
        pen(
            (x, y) == (b'a', b'c'),
            matches!((x, y), (b'g', b'c') | (b'a', b't')),
        ),
    ]
}

/// Best single intron for the read between `left` and `right`, by the two-sided banded search.
pub(crate) fn splice_split_dp(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> Option<Intron> {
    let (q0, q1, t0, t1) = split_window(chr, seq, left, right)?;
    let n = q1 - q0;
    let (band, reach) = (16 + (n >> 3), n + 16 + (n >> 3));
    let ltarget = chr.ref_seq.get(t0..(t0 + reach).min(t1))?;
    let rstart = t1.saturating_sub(reach).max(t0);
    let rtarget: Vec<u8> = chr.ref_seq.get(rstart..t1)?.iter().rev().copied().collect();
    let rquery: Vec<u8> = seq[q0..q1].iter().rev().copied().collect();
    let dsite: Vec<[i32; 2]> = (0..=ltarget.len())
        .map(|j| donor_site(chr, t0 + j))
        .collect();
    let asite: Vec<[i32; 2]> = (0..=rtarget.len())
        .map(|j| acceptor_site(chr, t1 - j))
        .collect();
    let lm = row_maxima(&seq[q0..q1], ltarget, band, &dsite);
    let rm = row_maxima(&rquery, &rtarget, band, &asite);
    // The junction lies between the clusters (inside their overlap when anchors overlap it).
    let (lo, hi) = (left.0.min(right.0) as usize, left.0.max(right.0) as usize);
    let mut best: Option<(i32, usize, usize)> = None;
    for (i, lrow) in lm
        .iter()
        .enumerate()
        .filter(|&(i, _)| (lo..=hi).contains(&(q0 + i)))
    {
        for s in 0..2 {
            let ((ls, lj), (rs, rj)) = (lrow[s], rm[n - i][s]);
            let (d, a) = (t0 + lj, t1 - rj);
            if a >= d + MIN_INTRON_BP && best.is_none_or(|b| ls + rs > b.0) {
                best = Some((ls + rs, d, a));
            }
        }
    }
    let (_, d, a) = best?;
    let st = canonical_motif_score(&chr.ref_seq, d, a).1;
    Some((u32::try_from(d).ok()?, u32::try_from(a).ok()?, st))
}

/// `log2` intron-length cost: a middle exon splits one intron into two and pays about one more.
fn intron_cost((d, a, _): Intron) -> i32 {
    i32::try_from(a.saturating_sub(d).max(1).ilog2()).unwrap_or(0)
}

/// Iterative split: when the single intron `one` leaves the read gap poorly explained, place a
/// middle exon from exact local matches of the gap inside `one` and keep the two-intron structure
/// if its banded alignment, junction priors and intron costs out-score `one`.
pub(crate) fn bridge_novel_exon(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    one: Intron,
) -> Option<(Intron, Intron)> {
    if right.0 < left.0 + PE_MIN_READ {
        return None;
    }
    let win = split_window(chr, seq, left, right)?;
    let (q0, q1, t0, t1) = win;
    let s1 = window_score(chr, seq, win, one)? + junction_prior(chr, one) - intron_cost(one);
    let perfect = 2 * i32::try_from(q1 - q0).ok()?;
    if perfect - s1 < PE_TRIGGER_DEFICIT {
        return None;
    }
    let lo = one.0 + u32::try_from(MIN_INTRON_BP).ok()?;
    let hi = one.1.checked_sub(u32::try_from(MIN_INTRON_BP).ok()?)?;
    let runs: Vec<LongAnchor> = local_window_runs(
        &chr.ref_seq,
        &seq[left.0 as usize..right.0 as usize],
        (lo, hi),
    )
    .into_iter()
    .map(|a| LongAnchor {
        r_pos: a.r_pos + left.0,
        ..a
    })
    .collect();
    let group = gap_exon_anchors(chr, seq, runs, (diag(left), diag(right)));
    let (first, last) = (group.first()?, group.last()?);
    let end = |a: &LongAnchor| (a.r_pos + u32::from(a.len), a.g_pos + u32::from(a.len));
    let j1 = pick_intron(chr, seq, left, (first.r_pos, first.g_pos), None);
    let j2 = pick_intron(chr, seq, end(last), right, None);
    if (j1.0 as usize) < t0 || (j2.1 as usize) > t1 || j1.1 + PE_MIN_LEN > j2.0 || j1.0 >= j1.1 {
        return None;
    }
    let r = &chr.ref_seq;
    let target = [
        &r[t0..j1.0 as usize],
        &r[j1.1 as usize..j2.0 as usize],
        &r[j2.1 as usize..t1],
    ]
    .concat();
    let s2 = global_affine_score(&seq[q0..q1], &target)
        + junction_prior(chr, j1)
        + junction_prior(chr, j2)
        - intron_cost(j1)
        - intron_cost(j2);
    (s2 > s1).then_some((j1, j2))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::SpliceStrand;

    fn genome(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[usize::try_from(x & 3).unwrap_or(0)]
            })
            .collect()
    }

    /// Unbanded reference: best forward-prefix score at donor `d` + its site score + backward
    /// suffix score at acceptor `a` + its site score, over every split row, `d`, `a` (`a - d >= 50`)
    /// and strand, from full Gotoh matrices.
    fn full_split(chr: &IndexedChrom, read: &[u8], t0: usize, t1: usize) -> i32 {
        let full = |query: &[u8], target: &[u8]| {
            let mut rows = Vec::new();
            gotoh_rows(query, target, query.len() + target.len(), |_, _, sc| {
                rows.push(sc.to_vec());
            });
            rows
        };
        let refs = &chr.ref_seq[t0..t1];
        let fwd = full(read, refs);
        let rev_read: Vec<u8> = read.iter().rev().copied().collect();
        let rev_ref: Vec<u8> = refs.iter().rev().copied().collect();
        let bwd = full(&rev_read, &rev_ref);
        (0..=read.len())
            .map(|row| best_pair(chr, &fwd[row], &bwd[read.len() - row], (t0, t1)))
            .max()
            .unwrap_or(NEG)
    }

    fn best_pair(chr: &IndexedChrom, fwd: &[i32], bwd: &[i32], (t0, t1): (usize, usize)) -> i32 {
        let mut best = NEG;
        for (dj, &fv) in fwd.iter().enumerate() {
            for (aj, &bv) in bwd.iter().enumerate() {
                let (d, a) = (t0 + dj, t1 - aj);
                if a >= d + MIN_INTRON_BP {
                    let (ds, acc) = (donor_site(chr, d), acceptor_site(chr, a));
                    best = best.max(fv + bv + (ds[0] + acc[0]).max(ds[1] + acc[1]));
                }
            }
        }
        best
    }

    #[test]
    fn banded_split_matches_full_matrix_reference() {
        for seed in [3u64, 11, 29] {
            let mut g = genome(1_200, 0x9E37_79B9_7F4A_7C15 ^ seed);
            g[400..402].copy_from_slice(b"GT");
            g[798..800].copy_from_slice(b"AG");
            // Spliced read with a 2-bp deletion and a mismatch near the junction.
            let mut read = [&g[340..400], &g[800..860]].concat();
            read.drain(52..54);
            read[70] = if read[70] == b'A' { b'C' } else { b'A' };
            let chr = IndexedChrom {
                ref_seq: g,
                ..IndexedChrom::default()
            };
            let (left, right) = ((30, 370), (88, 830));
            let (q0, q1, t0, t1) = split_window(&chr, &read, left, right).unwrap_or_default();
            let Some(j) = splice_split_dp(&chr, &read, left, right) else {
                panic!("no split");
            };
            assert_eq!((j.0, j.1), (400, 800));
            // Banded optimum equals the unbanded optimum over every split, donor and acceptor.
            let banded = window_score(&chr, &read, (q0, q1, t0, t1), j).unwrap_or(NEG)
                + donor_site(&chr, 400)[0]
                + acceptor_site(&chr, 800)[0];
            assert_eq!(banded, full_split(&chr, &read[q0..q1], t0, t1));
            assert_eq!(j.2, SpliceStrand::Forward);
        }
    }

    #[test]
    fn noisy_pseudoexon_without_anchors_is_bridged() {
        let mut g = genome(5_000, 0x2545_F491_4F6C_DD1D);
        for (p, m) in [
            (1_200, b"GT"),
            (1_998, b"AG"),
            (2_040, b"GT"),
            (2_998, b"AG"),
        ] {
            g[p..p + 2].copy_from_slice(m);
        }
        let chr = IndexedChrom {
            ref_seq: g.clone(),
            annotated_donors: vec![(1_200, 3_000, SpliceStrand::Forward)],
            annotated_acceptors: vec![(3_000, 1_200, SpliceStrand::Forward)],
            ..IndexedChrom::default()
        };
        // 40-bp pseudoexon 2000..2040 with two read errors; clusters end / start 30 bp from it.
        let mut pe = g[2_000..2_040].to_vec();
        for k in [5, 31] {
            pe[k] = if pe[k] == b'A' { b'C' } else { b'A' };
        }
        let read = [&g[1_000..1_200], &pe, &g[3_000..3_200]].concat();
        let one = (1_200, 3_000, SpliceStrand::Forward);
        let got = bridge_novel_exon(&chr, &read, (170, 1_170), (270, 3_030), one);
        assert_eq!(
            got.map(|(a, b)| (a.0, a.1, b.0, b.1)),
            Some((1_200, 2_000, 2_040, 3_000))
        );
        // The annotated isoform itself gets no exon.
        let plain = [&g[1_000..1_200], &g[3_000..3_200]].concat();
        assert!(bridge_novel_exon(&chr, &plain, (170, 1_170), (230, 3_030), one).is_none());
    }
}
