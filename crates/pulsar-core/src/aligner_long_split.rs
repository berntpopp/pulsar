//! Sequence-scored intron choice between two long-read exon clusters, and recovery of unanchored
//! internal exons (pseudoexons, short cassette exons) inside a chained intron.
//!
//! Choosing an intron by geometry alone (the annotated intron whose length best matches the read
//! gap) forces a novel splice site a few bp from an annotated one onto the annotated intron, with
//! the shift absorbed as an indel; and a canonical-motif preference shifts a junction whose
//! reference motif is non-canonical (e.g. a variant-created donor) onto a nearby `GT`/`AG` with
//! flanking deletions. Here each candidate is re-aligned base by base over the read gap, and a
//! fixed annotated-site bonus and non-canonical penalty (the minimap2 `--junc-bonus` / `-C` idea)
//! act as priors on top of the sequence evidence.

use crate::aligner::IndexedChrom;
use crate::aligner_long_cand::local_window_anchors;
use crate::aligner_long_chain::LongAnchor;
use crate::aligner_long_cigar::{count_exact, refine_denovo_intron_split};
use crate::aligner_long_gapdp::{global_affine_score, splice_split_dp};
use crate::splice_motif::canonical_motif_score;
use crate::splicing::SpliceStrand;

/// `(donor, acceptor, strand)` of a candidate intron.
pub(crate) type Intron = (u32, u32, SpliceStrand);

/// Read / genome flank (bp) beyond the two cluster ends included in the re-alignment window.
pub(crate) const SPLIT_FLANK: u32 = 32;
/// Flank of the indel-free mismatch check: the cluster ends are exact anchors, so a few bases
/// suffice and a short neighbouring exon does not pollute the count.
const CLEAN_FLANK: u32 = 8;
/// Score bonus per annotated splice site (match = +2, so one site is worth four matched bases).
const ANNOT_SITE_BONUS: i32 = 8;
/// Penalty for a minor canonical motif (`GC-AG`, `AT-AC`).
const MINOR_MOTIF_PENALTY: i32 = 4;
/// Penalty for a non-canonical motif without annotation, equal to a 3-bp gap: a reference
/// non-canonical junction (e.g. variant-created) wins only when every canonical alternative needs a
/// >= 4-bp indel or two more mismatches next to the splice site.
const NONCANON_PENALTY: i32 = 10;
const MIN_INTRON_BP: u32 = 50;
/// Read bases between two chained anchors across an intron that trigger a search for an exon.
const GAP_EXON_MIN_READ: u32 = 24;
/// Max diagonal spread of the local anchors of one recovered exon (ONT indel drift).
const GAP_EXON_DIAG_TOL: i64 = 16;
/// Recovered-exon anchors closer than this to a flanking cluster's diagonal are exon continuation.
const FLANK_DIAG_TOL: i64 = 30;

/// Intron for the read between two clusters: the annotated intron (or known donor / acceptor
/// pair) whose length fits the read gap is only a candidate for [`pick_intron`].
pub(crate) fn snap_or_refine_single_intron(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    precise: bool,
) -> (u32, u32, SpliceStrand) {
    let (r1, g1) = left;
    let (r2, g2) = right;
    let (dr_gap, lo_d) = (r2.saturating_sub(r1), g1.saturating_sub(24));
    let (hi_d, tol) = (g1 + dr_gap + 40, i64::from(18 + (dr_gap >> 2)));
    let idx = chr.annotated_donors.partition_point(|&(d, _, _)| d < lo_d);

    let mut best_gtf: Option<(i64, u32, u32, SpliceStrand)> = None;
    for &(d, a, st) in &chr.annotated_donors[idx..] {
        if d > hi_d {
            break;
        }
        if a < d + MIN_INTRON_BP || a > g2 + 32 || g2 + dr_gap + 40 < a {
            continue;
        }
        let exp_dr = (i64::from(d) - i64::from(g1)) + (i64::from(g2) - i64::from(a));
        let err = (exp_dr - i64::from(dr_gap)).abs();
        if err <= tol && best_gtf.is_none_or(|b| err < b.0) {
            best_gtf = Some((err, d, a, st));
        }
    }
    let known = best_gtf
        .map(|(_, d, a, st)| (d, a, st))
        .or_else(|| try_pair_known_splice_sites(chr, left, right));
    pick_intron(chr, seq, (left, right), known, precise)
}

fn try_pair_known_splice_sites(
    chr: &IndexedChrom,
    (r1, g1): (u32, u32),
    (r2, g2): (u32, u32),
) -> Option<(u32, u32, SpliceStrand)> {
    let dr_gap = r2.saturating_sub(r1);
    let d_idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g1.saturating_sub(16));
    let a_idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g2.saturating_sub(dr_gap + 16));
    let tol = i64::from(12 + (dr_gap >> 3));
    let mut best: Option<(i64, u32, u32, SpliceStrand)> = None;

    for &(d, _, st_d) in chr.annotated_donors[d_idx..]
        .iter()
        .take_while(|&&(d, _, _)| d <= g1 + dr_gap + 16)
    {
        for &(a, _, st_a) in chr.annotated_acceptors[a_idx..]
            .iter()
            .take_while(|&&(a, _, _)| a <= g2 + 16)
        {
            if a >= d + MIN_INTRON_BP && (st_d == st_a || st_d == SpliceStrand::Unknown) {
                let exp_dr = (i64::from(d) - i64::from(g1)) + (i64::from(g2) - i64::from(a));
                let err = (exp_dr - i64::from(dr_gap)).abs();
                if err <= tol && best.is_none_or(|b| err < b.0) {
                    best = Some((err, d, a, st_d));
                }
            }
        }
    }
    best.map(|(_, d, a, st)| (d, a, st))
}

/// Intron between `left` and `right`: the annotated / known-site candidate `known` when no other
/// split can out-score it, else the better re-aligned of `known` and the banded splice-aware split.
pub(crate) fn pick_intron(
    chr: &IndexedChrom,
    seq: &[u8],
    (left, right): ((u32, u32), (u32, u32)),
    known: Option<Intron>,
    precise: bool,
) -> Intron {
    // Both sites of `known` are annotated (+16); a rival shares at most one (+8) and gains <= 6 per
    // mismatch it removes, so an indel-free `known` with <= 1 mismatch is already optimal.
    if let Some(k) =
        known.filter(|&k| ungapped_mismatches(chr, seq, left, right, k).is_some_and(|m| m <= 1))
    {
        return k;
    }
    // The banded splice-aware split covers every split near both cluster diagonals. The motif-scan
    // de novo split (any read offset between the clusters) is consulted only when the banded split
    // is non-canonical or the window leaves the chromosome.
    // Candidate loci are only ranked (by chain score): the cheap split suffices until one wins.
    let dp = precise
        .then(|| splice_split_dp(chr, seq, left, right))
        .flatten();
    let Some(dp) = dp else {
        return known.unwrap_or_else(|| refine_denovo_intron_split(chr, seq, left, right));
    };
    let denovo =
        (junction_prior(chr, dp) < 0).then(|| refine_denovo_intron_split(chr, seq, left, right));
    if known.is_none_or(|k| (k.0, k.1) == (dp.0, dp.1)) && denovo.is_none() {
        return dp;
    }
    let cands = [known, Some(dp), denovo];
    choose_intron(
        chr,
        seq,
        left,
        right,
        &cands.into_iter().flatten().collect::<Vec<_>>(),
    )
    .unwrap_or(dp)
}

/// Read-window mismatches of intron `(d, a)` placed without an indel on the two cluster diagonals;
/// `None` if `(d, a)` implies an indel or leaves the window.
pub(crate) fn ungapped_mismatches(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    (donor, acceptor, _): Intron,
) -> Option<u32> {
    let (q0, q1, _, _) = split_window(chr, seq, left, right, CLEAN_FLANK)?;
    let (dl, dr) = (diag(left), diag(right));
    let split = usize::try_from(i64::from(donor) - dl).ok()?;
    if i64::from(acceptor) - dr != i64::from(donor) - dl || !(q0..=q1).contains(&split) {
        return None;
    }
    let mut mm = 0u32;
    for (lo, hi, dg) in [(q0, split, dl), (split, q1, dr)] {
        let g = on_diag(lo, dg)?;
        let t = chr.ref_seq.get(g..g + (hi - lo))?;
        mm += u32::try_from(hi - lo - count_exact(&seq[lo..hi], t)).ok()?;
    }
    Some(mm)
}

/// Pick the best of `cands` (first wins ties) for the read between `left = (r1, g1)` (end of the
/// upstream cluster) and `right = (r2, g2)` (start of the downstream cluster). `None` if no
/// candidate fits the re-alignment window.
fn choose_intron(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    cands: &[Intron],
) -> Option<Intron> {
    // Candidates that align the read identically (a repeat-shift of the same intron) differ only in
    // their prior: keep the better one and skip its re-alignment.
    let mut uniq: Vec<Intron> = Vec::with_capacity(cands.len());
    for &c in cands {
        match uniq
            .iter_mut()
            .find(|u| same_alignment(&chr.ref_seq, **u, c))
        {
            Some(u) if junction_prior(chr, c) > junction_prior(chr, *u) => *u = c,
            Some(_) => {}
            None => uniq.push(c),
        }
    }
    if uniq.len() <= 1 {
        return uniq.first().copied();
    }
    let win = split_window(chr, seq, left, right, SPLIT_FLANK)?;
    let mut best: Option<(i32, Intron)> = None;
    for &c in &uniq {
        if let Some(s) = window_score(chr, seq, win, c).map(|s| s + junction_prior(chr, c))
            && best.is_none_or(|b| s > b.0)
        {
            best = Some((s, c));
        }
    }
    best.map(|b| b.1)
}

/// `true` if introns `x` and `y` have one length and the bases between their donors equal those
/// between their acceptors, so any read aligns identically across either.
fn same_alignment(ref_seq: &[u8], x: Intron, y: Intron) -> bool {
    let (lo, hi) = (x.0.min(y.0) as usize, x.0.max(y.0) as usize);
    let len = x.1.wrapping_sub(x.0) as usize;
    y.1.wrapping_sub(y.0) as usize == len
        && hi - lo <= SPLIT_FLANK as usize
        && ref_seq.get(lo..hi) == ref_seq.get(lo + len..hi + len)
}

/// Genome position of read position `q` on diagonal `d`.
fn on_diag(q: usize, d: i64) -> Option<usize> {
    usize::try_from(i64::try_from(q).ok()? + d).ok()
}

#[inline]
pub(crate) fn diag((r, g): (u32, u32)) -> i64 {
    i64::from(g) - i64::from(r)
}

/// `(q0, q1, t0, t1)`: read window around the gap, with genome bounds on the flanking diagonals.
pub(crate) fn split_window(
    chr: &IndexedChrom,
    seq: &[u8],
    (r1, g1): (u32, u32),
    (r2, g2): (u32, u32),
    flank: u32,
) -> Option<(usize, usize, usize, usize)> {
    let q0 = r1.min(r2).saturating_sub(flank);
    let t0 = g1.checked_sub(r1 - q0)?;
    let q1 = (r1.max(r2) + flank).min(u32::try_from(seq.len()).ok()?);
    let t1 = g2.checked_add(q1.checked_sub(r2)?)?;
    (t1 as usize <= chr.ref_seq.len() && q0 < q1).then_some((
        q0 as usize,
        q1 as usize,
        t0 as usize,
        t1 as usize,
    ))
}

/// Global banded alignment score of `read[q0..q1]` against `ref[t0..d] + ref[a..t1]`.
pub(crate) fn window_score(
    chr: &IndexedChrom,
    seq: &[u8],
    (q0, q1, t0, t1): (usize, usize, usize, usize),
    (d, a, _): Intron,
) -> Option<i32> {
    let (d, a) = (d as usize, a as usize);
    if d < t0 || a > t1 || a < d + MIN_INTRON_BP as usize {
        return None;
    }
    let t = [&chr.ref_seq[t0..d], &chr.ref_seq[a..t1]].concat();
    Some(global_affine_score(&seq[q0..q1], &t))
}

/// Annotated-site bonus minus motif penalty (an annotated intron keeps its motif unpenalised).
pub(crate) fn junction_prior(chr: &IndexedChrom, (d, a, _): Intron) -> i32 {
    let has = |v: &[Intron], p: u32| {
        v.get(v.partition_point(|x| x.0 < p))
            .is_some_and(|x| x.0 == p)
    };
    let (ad, aa) = (
        has(&chr.annotated_donors, d),
        has(&chr.annotated_acceptors, a),
    );
    let bonus = ANNOT_SITE_BONUS * (i32::from(ad) + i32::from(aa));
    if ad && aa {
        return bonus;
    }
    bonus
        - match canonical_motif_score(&chr.ref_seq, d as usize, a as usize).0 {
            10 => 0,
            5 => MINOR_MOTIF_PENALTY,
            _ => NONCANON_PENALTY,
        }
}

/// Add local exact-match anchors of an unanchored internal exon to `chain`: between consecutive
/// chained anchors that jump an intron while leaving `>= GAP_EXON_MIN_READ` read bases unanchored,
/// search the intron for those bases (index seeds miss short exons in repeats such as `Alu`-derived
/// pseudoexons, and sparse noisy-read seeds miss short exons entirely).
pub(crate) fn fill_intron_gaps(chr: &IndexedChrom, seq: &[u8], chain: &mut Vec<LongAnchor>) {
    let mut add = Vec::new();
    for w in chain.windows(2) {
        let (p, n) = (w[0], w[1]);
        let (pr, pg) = (p.r_pos + u32::from(p.len), p.g_pos + u32::from(p.len));
        if n.r_pos < pr + GAP_EXON_MIN_READ
            || n.g_pos < pg + (n.r_pos - pr) + 2 * MIN_INTRON_BP
            || n.r_pos as usize > seq.len()
        {
            continue;
        }
        let local = local_window_anchors(
            &chr.ref_seq,
            &seq[pr as usize..n.r_pos as usize],
            (pg, n.g_pos),
        );
        let shifted = local.into_iter().map(|a| LongAnchor {
            r_pos: a.r_pos + pr,
            ..a
        });
        add.extend(gap_exon_anchors(
            chr,
            seq,
            shifted.collect(),
            (diag((p.r_pos, p.g_pos)), diag((n.r_pos, n.g_pos))),
        ));
    }
    if !add.is_empty() {
        chain.extend(add);
        chain.sort_unstable();
    }
}

/// Score and rank up to 4 distinct diagonal anchor groups inside an intron gap away from both
/// flank diagonals, keeping only groups that beat an ungapped flank extension by `> 2` matches.
/// Returns `(anchors, is_annotated_exon, exact_matches)` sorted by `(matches + annot_bonus)` desc.
pub(crate) fn gap_exon_candidates(
    chr: &IndexedChrom,
    seq: &[u8],
    mut local: Vec<LongAnchor>,
    (d_prev, d_next): (i64, i64),
) -> Vec<(Vec<LongAnchor>, bool, usize)> {
    let dg = |a: &LongAnchor| diag((a.r_pos, a.g_pos));
    local.retain(|a| {
        dg(a).abs_diff(d_prev) > FLANK_DIAG_TOL.unsigned_abs()
            && dg(a).abs_diff(d_next) > FLANK_DIAG_TOL.unsigned_abs()
    });
    local.sort_unstable_by_key(|a| (dg(a), a.r_pos));
    let mut cands = Vec::new();
    let mut start = 0usize;
    for i in 0..local.len() {
        let end_group =
            i + 1 == local.len() || dg(&local[i + 1]) - dg(&local[i]) > GAP_EXON_DIAG_TOL;
        if !end_group {
            continue;
        }
        let mut group = local[start..=i].to_vec();
        start = i + 1;
        group.sort_unstable();
        group.dedup_by(|b, a| b.g_pos <= a.g_pos);
        if let Some((own, is_ann)) = score_gap_group(chr, seq, &group, (d_prev, d_next)) {
            cands.push((group, is_ann, own));
        }
    }
    cands.sort_by_key(|(_, is_ann, own)| {
        core::cmp::Reverse(own.saturating_add(if *is_ann { 8 } else { 0 }))
    });
    cands.truncate(4);
    cands
}

fn score_gap_group(
    chr: &IndexedChrom,
    seq: &[u8],
    group: &[LongAnchor],
    (d_prev, d_next): (i64, i64),
) -> Option<(usize, bool)> {
    let (first, last) = (group.first()?, group.last()?);
    let (q0, q1) = (
        first.r_pos as usize,
        (last.r_pos + u32::from(last.len)) as usize,
    );
    let count_on = |d: i64| {
        let g0 = on_diag(q0, d)?;
        Some(count_exact(
            seq.get(q0..q1)?,
            chr.ref_seq.get(g0..g0 + (q1 - q0))?,
        ))
    };
    let own = count_on(diag((first.r_pos, first.g_pos)))?;
    let flank = count_on(d_prev).max(count_on(d_next)).unwrap_or(0);
    if own <= flank + 2 {
        return None;
    }
    let is_ann = has_annot_exon_near(chr, first.g_pos, last.g_pos + u32::from(last.len));
    Some((own, is_ann))
}

fn has_annot_exon_near(chr: &IndexedChrom, g_lo: u32, g_hi: u32) -> bool {
    let a_lo = g_lo.saturating_sub(32);
    let a_idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < a_lo);
    let has_a = chr.annotated_acceptors[a_idx..]
        .first()
        .is_some_and(|&(a, _, _)| a <= g_lo.saturating_add(8));
    let d_lo = g_hi.saturating_sub(8);
    let d_idx = chr.annotated_donors.partition_point(|&(d, _, _)| d < d_lo);
    let has_d = chr.annotated_donors[d_idx..]
        .first()
        .is_some_and(|&(d, _, _)| d <= g_hi.saturating_add(32));
    has_a && has_d
}

/// Best candidate exon group in an intron gap; skips ambiguous near-ties between unannotated copies
/// so diverged intronic exon copies in large genes do not inject false junctions (`#410`).
pub(crate) fn gap_exon_anchors(
    chr: &IndexedChrom,
    seq: &[u8],
    local: Vec<LongAnchor>,
    flank_diags: (i64, i64),
) -> Vec<LongAnchor> {
    let cands = gap_exon_candidates(chr, seq, local, flank_diags);
    if cands.len() >= 2 && !cands[0].1 && cands[0].2 <= cands[1].2 + 2 {
        return Vec::new();
    }
    cands.into_iter().next().map_or_else(Vec::new, |c| c.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_exec::AlignConfig;
    use crate::aligner_long_chain::{INDEX_SEED_LEN, chain_locus_anchors};

    fn genome(sites: &[(usize, &[u8])]) -> Vec<u8> {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut g: Vec<u8> = (0..5_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect();
        for &(p, m) in sites {
            g[p..p + m.len()].copy_from_slice(m);
        }
        g
    }

    /// Index-like 21-mer anchors every 10 bp on `(read offset, genome start, length)` exon blocks.
    fn anchors(blocks: &[(u32, u32, u32)]) -> Vec<LongAnchor> {
        let mut out = Vec::new();
        for &(r0, g0, len) in blocks {
            for k in (0..=len - 21).step_by(10) {
                out.push(LongAnchor {
                    r_pos: r0 + k,
                    g_pos: g0 + k,
                    is_vwin: false,
                    len: INDEX_SEED_LEN,
                });
            }
        }
        out
    }

    fn introns(chr: &IndexedChrom, read: &[u8], blocks: &[(u32, u32, u32)]) -> Vec<(u32, u32)> {
        chain_locus_anchors(chr, read, &anchors(blocks), &AlignConfig::default(), true)
            .map(|(_, j, _, _)| j.iter().map(|j| (j.donor_pos, j.acceptor_pos)).collect())
            .unwrap_or_default()
    }

    fn annotated(g: Vec<u8>, introns: &[(u32, u32)]) -> IndexedChrom {
        let st = SpliceStrand::Forward;
        IndexedChrom {
            ref_seq: g,
            annotated_donors: introns.iter().map(|&(d, a)| (d, a, st)).collect(),
            annotated_acceptors: introns.iter().map(|&(d, a)| (a, d, st)).collect(),
            ..IndexedChrom::default()
        }
    }

    #[test]
    fn banded_affine_score_matches_full_gotoh() {
        // Unbanded Gotoh oracle over the full matrix.
        fn full(query: &[u8], target: &[u8]) -> i32 {
            let neg = -(1 << 29);
            let gap = |k: usize| -4 - 2 * i32::try_from(k).unwrap_or(0);
            let cols = target.len();
            let mut prev: Vec<(i32, i32)> = (0..=cols)
                .map(|c| (if c == 0 { 0 } else { gap(c) }, neg))
                .collect();
            for (row, &qb) in query.iter().enumerate() {
                let mut cur = vec![(gap(row + 1), neg); cols + 1];
                let mut horiz = neg;
                for col in 1..=cols {
                    let vert = (prev[col].0 - 6).max(prev[col].1 - 2);
                    horiz = (cur[col - 1].0 - 6).max(horiz - 2);
                    let sub = prev[col - 1].0 + if qb == target[col - 1] { 2 } else { -4 };
                    cur[col] = (sub.max(horiz).max(vert), vert);
                }
                prev = cur;
            }
            prev[cols].0
        }
        let g = genome(&[]);
        for (a, b, c, d) in [
            (0, 30, 0, 30),
            (5, 40, 5, 33),
            (100, 112, 300, 330),
            (7, 7, 9, 20),
        ] {
            let (q, t) = (&g[a..b], &g[c..d]);
            assert_eq!(global_affine_score(q, t), full(q, t));
        }
        let mut q = g[1000..1040].to_vec();
        q.drain(10..14);
        assert_eq!(global_affine_score(&q, &g[1000..1040]), 36 * 2 - 12);
    }

    #[test]
    fn alt_donor_4bp_from_annotated_donor_is_not_snapped() {
        // Annotated intron 1200..3000; an A5SS read uses the GT 4 bp downstream (1204..3000).
        let g = genome(&[(1200, b"GTAAGTAA"), (2998, b"AG")]);
        let chr = annotated(g.clone(), &[(1200, 3000)]);
        let a5 = [&g[1000..1204], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &a5, &[(0, 1000, 180), (224, 3020, 180)]),
            [(1204, 3000)]
        );
        // The annotated isoform itself, and a read with a 1-bp deletion at the exon end, stay annotated.
        let ann = [&g[1000..1200], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &ann, &[(0, 1000, 180), (220, 3020, 180)]),
            [(1200, 3000)]
        );
        let del = [&g[1000..1199], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &del, &[(0, 1000, 179), (219, 3020, 180)]),
            [(1200, 3000)]
        );
    }

    #[test]
    fn noncanonical_reference_donor_is_kept_exact() {
        // A variant-created donor: the reference reads `TT` at the true donor, with a `GT` 5 bp
        // downstream and an `AG` 2 bp upstream of the true acceptor that a motif-first split prefers.
        let g = genome(&[(1198, b"AATTCCCGTA"), (2996, b"AGGC")]);
        let chr = annotated(g.clone(), &[]);
        let read = [&g[1000..1200], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &read, &[(0, 1000, 180), (220, 3020, 180)]),
            [(1200, 3000)]
        );
    }

    #[test]
    fn unanchored_pseudoexon_inside_intron_is_recovered() {
        // exon1 1000..1200, 60-bp pseudoexon 2000..2060 without index anchors, exon2 3000..3200.
        let g = genome(&[(1200, b"GT"), (1998, b"AG"), (2060, b"GT"), (2998, b"AG")]);
        let chr = annotated(g.clone(), &[(1200, 3000)]);
        let read = [&g[1000..1200], &g[2000..2060], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &read, &[(0, 1000, 180), (280, 3020, 180)]),
            [(1200, 2000), (2060, 3000)]
        );
        // Without the pseudoexon in the read, nothing is invented inside the intron.
        let skip = [&g[1000..1200], &g[3000..3200]].concat();
        assert_eq!(
            introns(&chr, &skip, &[(0, 1000, 180), (220, 3020, 180)]),
            [(1200, 3000)]
        );
    }
}
