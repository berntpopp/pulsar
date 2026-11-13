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
use crate::splice_motif::canonical_motif_score;
use crate::splicing::SpliceStrand;

/// `(donor, acceptor, strand)` of a candidate intron.
pub(crate) type Intron = (u32, u32, SpliceStrand);

/// Read / genome flank (bp) beyond the two cluster ends included in the re-alignment window.
const SPLIT_FLANK: u32 = 32;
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

/// Intron between `left` and `right`: the annotated / known-site candidate `known` when no other
/// split can out-score it, else the best re-aligned of `known`, the de novo split and the exact split.
pub(crate) fn pick_intron(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    known: Option<Intron>,
) -> Intron {
    // Both sites of `known` are annotated (+16); a rival shares at most one (+8) and gains <= 6 per
    // mismatch it removes, so an indel-free `known` with <= 1 mismatch is already optimal.
    if let Some(k) =
        known.filter(|&k| ungapped_mismatches(chr, seq, left, right, k).is_some_and(|m| m <= 1))
    {
        return k;
    }
    let denovo = refine_denovo_intron_split(chr, seq, left, right);
    if known.is_some_and(|k| (k.0, k.1) == (denovo.0, denovo.1)) {
        return denovo;
    }
    let cands = [
        known,
        Some(denovo),
        exact_split_candidate(chr, seq, left, right),
    ];
    choose_intron(
        chr,
        seq,
        left,
        right,
        &cands.into_iter().flatten().collect::<Vec<_>>(),
    )
    .unwrap_or(known.unwrap_or(denovo))
}

/// Read-window mismatches of intron `(d, a)` placed without an indel on the two cluster diagonals;
/// `None` if `(d, a)` implies an indel or leaves the window.
fn ungapped_mismatches(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
    (donor, acceptor, _): Intron,
) -> Option<u32> {
    let (q0, q1, _, _) = split_window(chr, seq, left, right)?;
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
    let win = split_window(chr, seq, left, right)?;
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

/// Ungapped split between the two cluster diagonals with the best mismatch + motif + annotation
/// score: the exact junction of a low-error read even when its reference motif is non-canonical.
fn exact_split_candidate(
    chr: &IndexedChrom,
    seq: &[u8],
    left: (u32, u32),
    right: (u32, u32),
) -> Option<Intron> {
    let (q0, q1, _, _) = split_window(chr, seq, left, right)?;
    let (dl, dr) = (diag(left), diag(right));
    if dr - dl < i64::from(MIN_INTRON_BP) {
        return None;
    }
    let mism = |q: usize, dg: i64| {
        let g = on_diag(q, dg)?;
        Some(u32::from(!seq[q].eq_ignore_ascii_case(chr.ref_seq.get(g)?)))
    };
    // suffix[k] = right-diagonal mismatches of read[q0 + k..q1].
    let mut suffix = vec![0u32; q1 - q0 + 1];
    for q in (q0..q1).rev() {
        suffix[q - q0] = suffix[q - q0 + 1] + mism(q, dr)?;
    }
    // The junction lies between the two clusters (inside their overlap when anchors overlap it).
    let (lo, hi) = (left.0.min(right.0) as usize, left.0.max(right.0) as usize);
    let (mut left_mm, mut best) = (0u32, None::<(i32, Intron)>);
    for q in q0..=q1 {
        if q < lo || q > hi {
            left_mm += if q < q1 { mism(q, dl)? } else { 0 };
            continue;
        }
        let (d, a) = (
            u32::try_from(on_diag(q, dl)?).ok()?,
            u32::try_from(on_diag(q, dr)?).ok()?,
        );
        let st = canonical_motif_score(&chr.ref_seq, d as usize, a as usize).1;
        let mm = i32::try_from(left_mm + suffix[q - q0]).unwrap_or(i32::MAX);
        let s = junction_prior(chr, (d, a, st)) - 6 * mm;
        if best.is_none_or(|b| s > b.0) {
            best = Some((s, (d, a, st)));
        }
        if q < q1 {
            left_mm += mism(q, dl)?;
        }
    }
    best.map(|b| b.1)
}

/// Genome position of read position `q` on diagonal `d`.
fn on_diag(q: usize, d: i64) -> Option<usize> {
    usize::try_from(i64::try_from(q).ok()? + d).ok()
}

#[inline]
fn diag((r, g): (u32, u32)) -> i64 {
    i64::from(g) - i64::from(r)
}

/// `(q0, q1, t0, t1)`: read window around the gap, with genome bounds on the flanking diagonals.
fn split_window(
    chr: &IndexedChrom,
    seq: &[u8],
    (r1, g1): (u32, u32),
    (r2, g2): (u32, u32),
) -> Option<(usize, usize, usize, usize)> {
    let q0 = r1.min(r2).saturating_sub(SPLIT_FLANK);
    let t0 = g1.checked_sub(r1 - q0)?;
    let q1 = (r1.max(r2) + SPLIT_FLANK).min(u32::try_from(seq.len()).ok()?);
    let t1 = g2.checked_add(q1.checked_sub(r2)?)?;
    (t1 as usize <= chr.ref_seq.len() && q0 < q1).then_some((
        q0 as usize,
        q1 as usize,
        t0 as usize,
        t1 as usize,
    ))
}

/// Global banded alignment score of `read[q0..q1]` against `ref[t0..d] + ref[a..t1]`.
fn window_score(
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

/// Score-only global Gotoh alignment (match +2, mismatch -4, gap `-4 - 2 * len`), banded to
/// `|len(q) - len(t)| + 16` around the end-to-end diagonal: both window ends sit on exact anchors.
fn global_affine_score(query: &[u8], target: &[u8]) -> i32 {
    const NEG: i32 = -(1 << 29);
    let (rows, cols) = (query.len(), target.len());
    let band = rows.abs_diff(cols) + 16;
    let gap = |len: usize| -4 - 2 * i32::try_from(len).unwrap_or(1 << 27);
    // `best[col]`: best score of the current row; `vert[col]`: best ending in a query-base gap.
    let (mut best, mut vert) = (vec![NEG; cols + 1], vec![NEG; cols + 1]);
    for (col, cell) in best.iter_mut().enumerate().take(band.min(cols) + 1) {
        *cell = if col == 0 { 0 } else { gap(col) };
    }
    for row in 1..=rows {
        let (lo, hi) = (row.saturating_sub(band), (row + band).min(cols));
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
    }
    best[cols]
}

/// Annotated-site bonus minus motif penalty (an annotated intron keeps its motif unpenalised).
fn junction_prior(chr: &IndexedChrom, (d, a, _): Intron) -> i32 {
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

/// The densest same-diagonal group of `local` away from both flank diagonals, kept only if it
/// matches its read bases better than an ungapped extension of either flanking exon.
fn gap_exon_anchors(
    chr: &IndexedChrom,
    seq: &[u8],
    mut local: Vec<LongAnchor>,
    (d_prev, d_next): (i64, i64),
) -> Vec<LongAnchor> {
    let dg = |a: &LongAnchor| diag((a.r_pos, a.g_pos));
    local.retain(|a| {
        dg(a).abs_diff(d_prev) > FLANK_DIAG_TOL.unsigned_abs()
            && dg(a).abs_diff(d_next) > FLANK_DIAG_TOL.unsigned_abs()
    });
    local.sort_unstable_by_key(|a| (dg(a), a.r_pos));
    let (mut best, mut start) = ((0usize, 0usize, 0u32), 0usize);
    for i in 0..local.len() {
        if i > 0 && dg(&local[i]) - dg(&local[i - 1]) > GAP_EXON_DIAG_TOL {
            start = i;
        }
        let cov: u32 = local[start..=i].iter().map(|a| u32::from(a.len)).sum();
        if cov > best.2 {
            best = (start, i + 1, cov);
        }
    }
    let mut group = local[best.0..best.1].to_vec();
    group.sort_unstable();
    group.dedup_by(|b, a| b.g_pos <= a.g_pos);
    let Some((first, last)) = group.first().zip(group.last()) else {
        return group;
    };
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
    let own = count_on(dg(first)).unwrap_or(0);
    let flank = count_on(d_prev).max(count_on(d_next)).unwrap_or(0);
    if own <= flank + 2 {
        group.clear();
    }
    group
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
        chain_locus_anchors(chr, read, &anchors(blocks), &AlignConfig::default())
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
