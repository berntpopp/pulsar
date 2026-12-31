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
    Intron, SPLIT_FLANK, diag, gap_exon_candidates, junction_prior, pick_intron, split_window,
    ungapped_mismatches, window_score,
};
use crate::splice_motif::canonical_motif_score;
use crate::splicing::SpliceStrand;

const NEG: i32 = -(1 << 29);
/// Read flank of the splice search beyond the cluster ends (exact anchors).
const DP_FLANK: u32 = 6;
const MIN_INTRON_BP: usize = 50;
/// Per-site score of an annotated donor or acceptor (the `ANNOT_SITE_BONUS` of the pair prior).
const SITE_ANNOTATED: i32 = 8;
/// Per-site penalties: half of the pair penalties for a minor / non-canonical motif.
const SITE_MINOR: i32 = 2;
const SITE_NONCANON: i32 = 5;
/// Read bases in a gap below which no middle exon is searched.
const PE_MIN_READ: u32 = 20;
/// Read bases in a gap below which no annotated middle exon is searched.
const PE_MIN_READ_ANNOT: u32 = 6;
/// Annotated middle exons aligned per gap, those of the best-fitting length first. GENCODE has up to
/// 14; an annotation with hundreds of alternative sites took minutes for one read.
const MAX_ANNOT_PAIRS: usize = 16;
/// Minimal single-intron alignment score deficit vs a perfect one (match = 2/base) that triggers
/// the search; it scales to 1.5 per unanchored gap base for long gaps.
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
        let q = query[row - 1];
        let (q_ok, q_up) = (q | 0x20 != b'n', q.to_ascii_uppercase());
        for col in lo.max(1)..=hi {
            let up = best[col];
            vert[col] = (up - 6).max(vert[col] - 2);
            horiz = (left - 6).max(horiz - 2);
            let same = q_ok && target[col - 1].to_ascii_uppercase() == q_up;
            let sub = diag + if same { 2 } else { -4 };
            diag = up;
            best[col] = sub.max(horiz).max(vert[col]);
            left = best[col];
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

/// Splice channels: forward / reverse U2 (`GT/GC-AG`, `CT-AC/GC`), forward / reverse U12
/// (`AT-AC`, `GT-AT`). Separate U12 channels keep a U12 site from pairing with a U2 one as minor.
const CHANNELS: usize = 4;

/// Per row `i`, the best `H[i][j] + site[j][s]` and its `j`, for every channel `s`.
fn row_maxima(
    query: &[u8],
    target: &[u8],
    band: usize,
    site: &[[i32; CHANNELS]],
) -> Vec<[(i32, usize); CHANNELS]> {
    let mut out = vec![[(NEG, 0usize); CHANNELS]; query.len() + 1];
    gotoh_rows(query, target, band, |row, lo, scores| {
        let Some(sites) = site.get(lo..lo + scores.len()) else {
            return;
        };
        let mut b = [(NEG, 0usize); CHANNELS];
        for (k, (&h, st)) in scores.iter().zip(sites).enumerate() {
            for (bs, &v) in b.iter_mut().zip(st) {
                if h + v > bs.0 {
                    *bs = (h + v, lo + k);
                }
            }
        }
        out[row] = b;
    });
    out
}

/// `mask[p - lo]` = strand bitmask of annotated sites in `v` (sorted by site) at `p in lo..=hi`:
/// bit 0 = forward (`+`), bit 1 = reverse (`-`), both = unknown/unstranded.
fn annotated_mask(v: &[Intron], lo: usize, hi: usize) -> Vec<u8> {
    let mut mask = vec![0u8; hi + 1 - lo];
    let start = v.partition_point(|x| (x.0 as usize) < lo);
    for x in v[start..].iter().take_while(|x| x.0 as usize <= hi) {
        let bit = match x.2 {
            SpliceStrand::Forward => 1,
            SpliceStrand::Reverse => 2,
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => 3,
        };
        mask[x.0 as usize - lo] |= bit;
    }
    mask
}

/// U2 channel score of a site: canonical 0, minor (`GC` donor) `-SITE_MINOR`, else non-canonical.
const fn u2_site(canon: bool, minor: bool) -> i32 {
    -[SITE_NONCANON, SITE_MINOR, 0][minor as usize + 2 * canon as usize]
}

/// U12 channel score of a site: only its own dinucleotide is a (minor) site.
const fn u12_site(is_motif: bool) -> i32 {
    if is_motif { -SITE_MINOR } else { NEG }
}

/// Channel scores (see [`CHANNELS`]) of an intron starting at `d`.
fn donor_site(chr: &IndexedChrom, d: usize, annot_mask: u8) -> [i32; CHANNELS] {
    let Some(&[x, y]) = chr.ref_seq.get(d..d + 2) else {
        return [NEG; CHANNELS];
    };
    let xy = [x | 0x20, y | 0x20];
    let mut sc = [
        u2_site(xy == *b"gt", xy == *b"gc"),
        u2_site(xy == *b"ct", false),
        u12_site(xy == *b"at"),
        u12_site(xy == *b"gt"),
    ];
    apply_annot_mask(&mut sc, annot_mask);
    sc
}

/// Channel scores (see [`CHANNELS`]) of an intron ending at `a`.
fn acceptor_site(chr: &IndexedChrom, a: usize, annot_mask: u8) -> [i32; CHANNELS] {
    let Some(&[x, y]) = a.checked_sub(2).and_then(|s| chr.ref_seq.get(s..a)) else {
        return [NEG; CHANNELS];
    };
    let xy = [x | 0x20, y | 0x20];
    let mut sc = [
        u2_site(xy == *b"ag", false),
        u2_site(xy == *b"ac", xy == *b"gc"),
        u12_site(xy == *b"ac"),
        u12_site(xy == *b"at"),
    ];
    apply_annot_mask(&mut sc, annot_mask);
    sc
}

fn apply_annot_mask(sc: &mut [i32; CHANNELS], annot_mask: u8) {
    if (annot_mask & 1) != 0 {
        (sc[0], sc[2]) = (SITE_ANNOTATED, SITE_ANNOTATED);
    }
    if (annot_mask & 2) != 0 {
        (sc[1], sc[3]) = (SITE_ANNOTATED, SITE_ANNOTATED);
    }
}

/// Best single intron for the read between `left` and `right`, by the two-sided banded search.
pub(crate) fn splice_split_dp(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> Option<Intron> {
    let (q0, q1, t0, t1) = split_window(chr, seq, left, right, DP_FLANK)?;
    let n = q1 - q0;
    let band = 8 + (n >> 4);
    let reach = n + band;
    let ltarget = chr.ref_seq.get(t0..(t0 + reach).min(t1))?;
    let rstart = t1.saturating_sub(reach).max(t0);
    let rtarget: Vec<u8> = chr.ref_seq.get(rstart..t1)?.iter().rev().copied().collect();
    let rquery: Vec<u8> = seq[q0..q1].iter().rev().copied().collect();
    let dmask = annotated_mask(&chr.annotated_donors, t0, t0 + ltarget.len());
    let dsite: Vec<[i32; CHANNELS]> = (0..=ltarget.len())
        .map(|j| donor_site(chr, t0 + j, dmask[j]))
        .collect();
    let amask = annotated_mask(&chr.annotated_acceptors, rstart, t1);
    let asite: Vec<[i32; CHANNELS]> = (0..=rtarget.len())
        .map(|j| acceptor_site(chr, t1 - j, amask[t1 - j - rstart]))
        .collect();
    let lm = row_maxima(&seq[q0..q1], ltarget, band, &dsite);
    let rm = row_maxima(&rquery, &rtarget, band, &asite);
    // The junction lies between the clusters (inside their overlap when anchors overlap it); an
    // exact anchor can run a few bases past it only where intron and exon bases coincide, so a
    // split outside costs 1 per base: it breaks such repeat-shift ties, never a motif difference.
    let (lo, hi) = (left.0.min(right.0) as usize, left.0.max(right.0) as usize);
    let mut best: Option<(i32, usize, usize)> = None;
    for (i, lrow) in lm.iter().enumerate() {
        let q = q0 + i;
        let outside =
            i32::try_from(lo.saturating_sub(q) + q.saturating_sub(hi)).unwrap_or(i32::MAX);
        for (&(ls, lj), &(rs, rj)) in lrow.iter().zip(&rm[n - i]) {
            let (d, a, sc) = (t0 + lj, t1 - rj, ls + rs - outside);
            if a >= d + MIN_INTRON_BP && best.is_none_or(|b| sc > b.0) {
                best = Some((sc, d, a));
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
    // An indel-free single intron with <= 1 mismatch explains every read base of the gap.
    if right.0 < left.0 + PE_MIN_READ_ANNOT
        || ungapped_mismatches(chr, seq, left, right, one).is_some_and(|m| m <= 1)
    {
        return None;
    }
    let win = split_window(chr, seq, left, right, SPLIT_FLANK)?;
    let (q0, q1, t0, t1) = win;
    let s1 = window_score(chr, seq, win, one)? + junction_prior(chr, one) - intron_cost(one);
    // A missing exon shows as read bases the single intron cannot place (an insertion), or as a
    // stretch aligned into the intron at mismatch-level identity (~4.5 points/base, far above
    // read noise at ~0.6/base).
    // The deficit threshold scales with the unanchored gap: the exact-anchored flanks add none.
    let (n, gap) = (
        i32::try_from(q1 - q0).ok()?,
        i32::try_from(right.0 - left.0).ok()?,
    );
    let placed = (one.0 as usize).saturating_sub(t0) + t1.saturating_sub(one.1 as usize);
    let excess = (q1 - q0).saturating_sub(placed);
    if excess < PE_MIN_READ as usize && 2 * n - s1 < PE_TRIGGER_DEFICIT.max((3 * gap) >> 1) {
        return None;
    }
    let annot = annotated_bridge(chr, seq, (left, right), win, s1);
    if right.0 < left.0 + PE_MIN_READ {
        return annot.map(|(_, j1, j2)| (j1, j2));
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
    let cands = gap_exon_candidates(chr, seq, runs, (diag(left), diag(right)));
    let mut scored: Vec<(i32, bool, Intron, Intron)> = cands
        .into_iter()
        .filter_map(|(group, is_ann, _)| {
            score_bridge_candidate(chr, seq, (left, right), win, (&group, is_ann, s1))
        })
        .collect();
    scored.extend(annot.map(|(s2, j1, j2)| (s2, true, j1, j2)));
    scored.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
    let &(best_s2, is_ann, j1, j2) = scored.first()?;
    if scored
        .get(1)
        .is_some_and(|s| !is_ann && !s.1 && best_s2 - s.0 <= 6)
    {
        return None;
    }
    Some((j1, j2))
}

/// Banded alignment score of the window with introns `j1` and `j2`, plus their priors and costs.
fn two_intron_score(
    chr: &IndexedChrom,
    seq: &[u8],
    (q0, q1, t0, t1): (usize, usize, usize, usize),
    (j1, j2): (Intron, Intron),
) -> Option<i32> {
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
    Some(
        global_affine_score(&seq[q0..q1], &target)
            + junction_prior(chr, j1)
            + junction_prior(chr, j2)
            - intron_cost(j1)
            - intron_cost(j2),
    )
}

/// Best annotated middle exon (`d1 -> a1`, `d2 -> a2` both GTF introns) of the read gap that
/// out-scores the single intron's `s1`: at ~10% error a short exon often holds no exact 15-mer.
fn annotated_bridge(
    chr: &IndexedChrom,
    seq: &[u8],
    (left, right): ((u32, u32), (u32, u32)),
    win: (usize, usize, usize, usize),
    s1: i32,
) -> Option<(i32, Intron, Intron)> {
    let gap = right.0 - left.0;
    let tol = 16 + (gap >> 2);
    let near = |v: &[Intron], lo: u32, hi: u32| {
        v[v.partition_point(|x| x.0 < lo)..v.partition_point(|x| x.0 <= hi)].to_vec()
    };
    let firsts = near(
        &chr.annotated_donors,
        left.1.saturating_sub(16),
        left.1 + gap + 16,
    );
    let lasts = near(
        &chr.annotated_acceptors,
        right.1.saturating_sub(gap + 16),
        right.1 + 16,
    );
    let mut pairs: Vec<(u64, Intron, Intron)> = Vec::new();
    for &(d1, a1, st1) in &firsts {
        for &(a2, d2, st2) in &lasts {
            let placed = (i64::from(d1) - i64::from(left.1))
                + (i64::from(right.1) - i64::from(a2))
                + (i64::from(d2) - i64::from(a1));
            let err = placed.abs_diff(i64::from(gap));
            if d2 > a1 && st1 == st2 && err <= u64::from(tol) {
                pairs.push((err, (d1, a1, st1), (d2, a2, st2)));
            }
        }
    }
    pairs.sort_by_key(|p| p.0);
    let mut best: Option<(i32, Intron, Intron)> = None;
    for &(_, j1, j2) in pairs.iter().take(MAX_ANNOT_PAIRS) {
        if let Some(s2) = two_intron_score(chr, seq, win, (j1, j2))
            && s2 > best.map_or(s1, |b| b.0)
        {
            best = Some((s2, j1, j2));
        }
    }
    best
}

fn score_bridge_candidate(
    chr: &IndexedChrom,
    seq: &[u8],
    (left, right): ((u32, u32), (u32, u32)),
    (q0, q1, t0, t1): (usize, usize, usize, usize),
    (group, is_ann, s1): (&[LongAnchor], bool, i32),
) -> Option<(i32, bool, Intron, Intron)> {
    let (first, last) = (group.first()?, group.last()?);
    let end = |a: &LongAnchor| (a.r_pos + u32::from(a.len), a.g_pos + u32::from(a.len));
    let j1 = pick_intron(chr, seq, (left, (first.r_pos, first.g_pos)), None, true);
    let j2 = pick_intron(chr, seq, (end(last), right), None, true);
    let s2 = two_intron_score(chr, seq, (q0, q1, t0, t1), (j1, j2))?;
    (s2 > s1).then_some((s2, is_ann, j1, j2))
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
                    let (ds, acc) = (donor_site(chr, d, 0), acceptor_site(chr, a, 0));
                    let pair = ds.iter().zip(acc).map(|(x, y)| x + y).max().unwrap_or(NEG);
                    best = best.max(fv + bv + pair);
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
            let (q0, q1, t0, t1) =
                split_window(&chr, &read, left, right, DP_FLANK).unwrap_or_default();
            let Some(j) = splice_split_dp(&chr, &read, left, right) else {
                panic!("no split");
            };
            assert_eq!((j.0, j.1), (400, 800));
            // Banded optimum equals the unbanded optimum over every split, donor and acceptor.
            let banded = window_score(&chr, &read, (q0, q1, t0, t1), j).unwrap_or(NEG)
                + donor_site(&chr, 400, 0)[0]
                + acceptor_site(&chr, 800, 0)[0];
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

    /// #355: a 19-bp middle exon (below the 20-bp excess trigger) still triggers the search.
    #[test]
    fn short_middle_exon_triggers_bridge() {
        let mut g = genome(5_000, 0x2545_F491_4F6C_DD1D);
        for (p, m) in [
            (1_200, b"GT"),
            (1_998, b"AG"),
            (2_019, b"GT"),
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
        let read = [&g[1_000..1_200], &g[2_000..2_019], &g[3_000..3_200]].concat();
        let one = (1_200, 3_000, SpliceStrand::Forward);
        let got = bridge_novel_exon(&chr, &read, (198, 1_198), (219, 3_000), one);
        assert_eq!(
            got.map(|(a, b)| (a.0, a.1, b.0, b.1)),
            Some((1_200, 2_000, 2_019, 3_000))
        );
    }

    /// #355: a U12 donor with a U2 acceptor (`AT-AG`) is not a minor pair: a read error next to a
    /// `GT-AG` junction must not shift it onto such a chimeric pair.
    #[test]
    fn chimeric_u12_u2_pair_does_not_beat_canonical_gt_ag() {
        let mut g = genome(1_200, 0x9E37_79B9_7F4A_7C15);
        g[394..404].copy_from_slice(b"CCCCATGTAA");
        g[794..808].copy_from_slice(b"TTAGAGTTTTAGAA");
        let mut read = [&g[340..398], b"AG", &g[800..860]].concat();
        read.drain(45..49);
        let chr = IndexedChrom {
            ref_seq: g,
            ..IndexedChrom::default()
        };
        let got = pick_intron(&chr, &read, ((56, 396), (86, 830)), None, true);
        assert_eq!((got.0, got.1), (400, 800));
    }

    /// #355: `N` in the read against `N` in the reference is no match.
    #[test]
    fn gotoh_rows_does_not_reward_n_vs_n() {
        assert_eq!(global_affine_score(b"NNNNNNNNNN", b"NNNNNNNNNN"), -40);
    }

    /// #394: a `+` annotated donor gets `SITE_ANNOTATED` on forward channels `{0, 2}` only, never
    /// on reverse channels `{1, 3}` (and symmetrically for `-` annotated sites).
    #[test]
    fn annotated_site_bonus_is_strand_specific() {
        let mut g = vec![b'A'; 100];
        g[20..22].copy_from_slice(b"GT");
        g[78..80].copy_from_slice(b"AC");
        let chr = IndexedChrom {
            ref_seq: g,
            annotated_donors: vec![(20, 80, SpliceStrand::Forward)],
            annotated_acceptors: vec![(80, 20, SpliceStrand::Reverse)],
            ..IndexedChrom::default()
        };
        let dm = annotated_mask(&chr.annotated_donors, 10, 30);
        assert_eq!(dm[10], 1);
        let ds = donor_site(&chr, 20, dm[10]);
        assert_eq!(ds[0], SITE_ANNOTATED);
        assert_eq!(ds[2], SITE_ANNOTATED);
        assert_ne!(ds[1], SITE_ANNOTATED);
        assert_ne!(ds[3], SITE_ANNOTATED);
        assert_eq!(ds[1], -SITE_NONCANON);
        assert_eq!(ds[3], -SITE_MINOR);

        let am = annotated_mask(&chr.annotated_acceptors, 70, 90);
        assert_eq!(am[10], 2);
        let acc = acceptor_site(&chr, 80, am[10]);
        assert_eq!(acc[1], SITE_ANNOTATED);
        assert_eq!(acc[3], SITE_ANNOTATED);
        assert_ne!(acc[0], SITE_ANNOTATED);
        assert_ne!(acc[2], SITE_ANNOTATED);
        assert_eq!(acc[0], -SITE_NONCANON);
        assert_eq!(acc[2], -SITE_MINOR);
    }

    /// A noisy annotated exon without any exact 15-mer is placed from the annotation; a read that
    /// skips it gets none.
    #[test]
    fn noisy_annotated_exon_without_exact_seed_is_bridged() {
        let mut g = genome(5_000, 0x2545_F491_4F6C_DD1D);
        for (p, m) in [
            (1_200, b"GT"),
            (1_998, b"AG"),
            (2_027, b"GT"),
            (2_998, b"AG"),
        ] {
            g[p..p + 2].copy_from_slice(m);
        }
        let st = SpliceStrand::Forward;
        let mut chr = IndexedChrom {
            ref_seq: g.clone(),
            annotated_donors: vec![(1_200, 2_000, st), (1_200, 3_000, st), (2_027, 3_000, st)],
            annotated_acceptors: vec![(2_000, 1_200, st), (3_000, 1_200, st), (3_000, 2_027, st)],
            ..IndexedChrom::default()
        };
        let mut exon = g[2_000..2_027].to_vec();
        for k in [8, 18] {
            exon[k] = if exon[k] == b'A' { b'C' } else { b'A' };
        }
        let read = [&g[1_000..1_200], &exon, &g[3_000..3_200]].concat();
        let one = (1_200, 3_000, st);
        let got = bridge_novel_exon(&chr, &read, (198, 1_198), (229, 3_002), one);
        assert_eq!(
            got.map(|(a, b)| (a.0, a.1, b.0, b.1)),
            Some((1_200, 2_000, 2_027, 3_000))
        );
        // Dense annotation: the exon is still among those aligned.
        for k in 1..60 {
            chr.annotated_donors.insert(0, (1_200, 2_000 - 3 * k, st));
            chr.annotated_acceptors.push((3_000, 2_027 + 3 * k, st));
        }
        let dense = bridge_novel_exon(&chr, &read, (198, 1_198), (229, 3_002), one);
        assert_eq!(dense, got);
        let mut skip = [&g[1_000..1_200], &g[3_000..3_200]].concat();
        for k in [185, 190, 206, 212] {
            skip[k] = if skip[k] == b'A' { b'C' } else { b'A' };
        }
        assert!(bridge_novel_exon(&chr, &skip, (180, 1_180), (220, 3_020), one).is_none());
    }

    /// An unannotated exon the read matches exactly wins over its annotated, diverged copy, however
    /// close the scores are: only near-ties between unannotated copies are ambiguous.
    #[test]
    fn exact_novel_exon_is_kept_next_to_a_diverged_annotated_copy() {
        let mut g = genome(5_000, 0x2545_F491_4F6C_DD1D);
        g.copy_within(1_500..1_540, 2_000);
        for p in [2_008, 2_020, 2_032] {
            g[p] = if g[p] == b'A' { b'C' } else { b'A' };
        }
        for (d, a) in [(1_200, 1_500), (1_540, 2_000), (2_040, 3_000)] {
            g[d..d + 2].copy_from_slice(b"GT");
            g[a - 2..a].copy_from_slice(b"AG");
        }
        let st = SpliceStrand::Forward;
        let read = [&g[1_000..1_200], &g[1_500..1_540], &g[3_000..3_200]].concat();
        let chr = IndexedChrom {
            ref_seq: g,
            annotated_donors: vec![(1_200, 2_000, st), (2_040, 3_000, st)],
            annotated_acceptors: vec![(2_000, 1_200, st), (3_000, 2_040, st)],
            ..IndexedChrom::default()
        };
        let one = (1_200, 3_000, st);
        let got = bridge_novel_exon(&chr, &read, (200, 1_200), (240, 3_000), one);
        assert_eq!(
            got.map(|(a, b)| (a.0, a.1, b.0, b.1)),
            Some((1_200, 1_500, 1_540, 3_000))
        );
    }
}
