//! Post-alignment junction hygiene for long reads: drop unsupported internal mini-exons and snap
//! junctions to nearby annotated introns.
//!
//! On simulated `HiFi` / `ONT` truth (`pulsar-sim`, `GRCh38` + `GENCODE`), most false long-read
//! junctions were (a) introns split by an all-`D` mini-exon built from a spurious intronic anchor
//! (`32596N11D568N` for a true `33175N`), and (b) junctions a few bp from the annotated intron, often
//! with a `D` run absorbed next to the `N`.

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, populate_long_alignment_cigar,
    resize_span,
};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand, classify_intron_motif};

/// Internal exons (between two introns) with fewer aligned `M` bases are dropped and their flanking
/// introns merged: on simulated truth, >95% of junctions next to such exons are false, and the
/// merged intron is usually exact.
const MIN_INTERNAL_EXON_ALIGNED: u32 = 10;
/// Search radius (bp) around an unannotated junction for an annotated intron, widened by `D` runs
/// flanking the `N`. The snap is kept only if the re-aligned DP score does not drop.
const SNAP_BP: u32 = 8;

/// Drop internal spans whose CIGAR segment holds `< MIN_INTERNAL_EXON_ALIGNED` `M` bases, merging the
/// flanking introns; spans matching an annotated exon (annotated acceptor start and donor end) are
/// kept. Returns `true` if spans changed (the caller must regenerate the `CIGAR`).
pub(crate) fn drop_unsupported_internal_exons(
    chr: &IndexedChrom,
    aln: &mut LongReadAlignment,
) -> bool {
    let n = aln.spans.len();
    if n < 3 || aln.junctions.len() + 1 != n {
        return false;
    }
    let mut m_per_span = vec![0u32; 1];
    for &op in &aln.cigar {
        match op & 0xF {
            CIGAR_OP_N => m_per_span.push(0),
            CIGAR_OP_M => {
                if let Some(m) = m_per_span.last_mut() {
                    *m += op >> 4;
                }
            }
            _ => {}
        }
    }
    let keep = |k: usize| {
        k == 0
            || k + 1 == n
            || m_per_span[k] >= MIN_INTERNAL_EXON_ALIGNED
            || is_annotated_exon(chr, aln.spans[k])
    };
    if m_per_span.len() != n || (0..n).all(keep) {
        return false;
    }
    let (mut spans, mut juncs): (Vec<AlignedSpan>, _) =
        (Vec::with_capacity(n), Vec::with_capacity(n));
    let mut prev_k = 0usize;
    for k in (0..n).filter(|&k| keep(k)) {
        if let Some(prev) = spans.last().copied() {
            let st = if prev_k + 1 == k {
                aln.junctions[k - 1].strand
            } else {
                classify_merged_intron_strand(chr, prev.end, aln.spans[k].start)
            };
            juncs.push(CandidateJunction::new(
                prev.end,
                aln.spans[k].start,
                0,
                0,
                st,
            ));
        }
        prev_k = k;
        spans.push(aln.spans[k]);
    }
    (aln.spans, aln.junctions) = (spans, juncs);
    true
}

fn classify_merged_intron_strand(chr: &IndexedChrom, d: u32, a: u32) -> SpliceStrand {
    let lo = chr.annotated_donors.partition_point(|&(x, _, _)| x < d);
    if let Some(&(_, _, st)) = chr.annotated_donors[lo..]
        .iter()
        .take_while(|&&(x, _, _)| x == d)
        .find(|&&(_, acc, _)| acc == a)
    {
        return st;
    }
    let (du, au) = (d as usize, a as usize);
    if du + 2 <= chr.ref_seq.len() && au >= 2 && au <= chr.ref_seq.len() {
        classify_intron_motif(
            chr.ref_seq[du],
            chr.ref_seq[du + 1],
            chr.ref_seq[au - 2],
            chr.ref_seq[au - 1],
        )
        .0
    } else {
        SpliceStrand::Unknown
    }
}

/// Per-span CIGAR statistics `(m_bases, q_bases, edits)` for terminal-exon hygiene (`#379`).
fn span_cigar_stats(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &LongReadAlignment,
) -> Vec<(u32, u32, u32)> {
    let mut stats = vec![(0u32, 0u32, 0u32); 1];
    let (mut q_idx, mut span_idx) = (0usize, 0usize);
    let mut g_pos = aln.spans.first().map_or(0, |s| s.start) as usize;
    for &word in &aln.cigar {
        let (len, op) = (word >> 4, word & 0xF);
        let Some(cur) = stats.last_mut() else {
            continue;
        };
        match op {
            CIGAR_OP_S => q_idx += len as usize,
            CIGAR_OP_I => {
                cur.1 += len;
                cur.2 += len;
                q_idx += len as usize;
            }
            CIGAR_OP_D => {
                cur.2 += len;
                g_pos += len as usize;
            }
            CIGAR_OP_N => {
                span_idx += 1;
                g_pos = aln
                    .spans
                    .get(span_idx)
                    .map_or(g_pos + len as usize, |s| s.start as usize);
                stats.push((0, 0, 0));
            }
            CIGAR_OP_M => {
                let mut mm = 0u32;
                for off in 0..len as usize {
                    if let (Some(&qb), Some(&rb)) =
                        (oriented.get(q_idx + off), chr.ref_seq.get(g_pos + off))
                        && !qb.eq_ignore_ascii_case(&rb)
                    {
                        mm += 1;
                    }
                }
                cur.0 += len;
                cur.1 += len;
                cur.2 += mm;
                q_idx += len as usize;
                g_pos += len as usize;
            }
            _ => {}
        }
    }
    stats
}

fn is_annotated_intron(chr: &IndexedChrom, d: u32, a: u32) -> bool {
    let lo = chr.annotated_donors.partition_point(|&(x, _, _)| x < d);
    chr.annotated_donors[lo..]
        .iter()
        .take_while(|&&(x, _, _)| x == d)
        .any(|&(_, acc, _)| acc == a)
}

/// Iteratively prune `0M`/deletion-only or high-error chimeric terminal exons across bogus
/// unannotated introns (`#379`), converting them to soft clips. Returns `true` if spans changed.
pub(crate) fn drop_unsupported_terminal_exons(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &mut LongReadAlignment,
) -> bool {
    let n_spans = aln.spans.len();
    if n_spans < 2 || aln.junctions.len() + 1 != n_spans {
        return false;
    }
    // O(terminal ops) fast skip: 90 %+ of reads have annotated terminal introns and non-empty
    // terminal `M` runs, avoiding a full-read `span_cigar_stats` walk.
    let (first_j, last_j) = (aln.junctions[0], aln.junctions[n_spans - 2]);
    if is_annotated_intron(chr, first_j.donor_pos, first_j.acceptor_pos)
        && is_annotated_intron(chr, last_j.donor_pos, last_j.acceptor_pos)
        && !has_zero_m_terminal_span(&aln.cigar)
    {
        return false;
    }
    let stats = span_cigar_stats(chr, oriented, aln);
    if stats.len() != n_spans {
        return false;
    }
    let bad_terminal = |sp_idx: usize, j_idx: usize| -> bool {
        let (m_bases, _q, ed) = stats[sp_idx];
        if m_bases == 0 {
            return true;
        }
        let junc = aln.junctions[j_idx];
        if is_annotated_intron(chr, junc.donor_pos, junc.acceptor_pos) {
            return false;
        }
        let (donor, acc) = (junc.donor_pos as usize, junc.acceptor_pos as usize);
        let canon = acc >= 2
            && donor + 2 <= chr.ref_seq.len()
            && acc <= chr.ref_seq.len()
            && classify_intron_motif(
                chr.ref_seq[donor],
                chr.ref_seq[donor + 1],
                chr.ref_seq[acc - 2],
                chr.ref_seq[acc - 1],
            )
            .1;
        if canon {
            ed.saturating_mul(3) > m_bases.saturating_add(ed) || (m_bases < 8 && ed >= 2)
        } else {
            m_bases < 15 || ed.saturating_mul(4) > m_bases.saturating_add(ed)
        }
    };
    let (mut lo, mut hi, mut trim_l, mut trim_r) = (0usize, n_spans, 0u32, 0u32);
    while lo + 1 < hi && bad_terminal(lo, lo) {
        trim_l = trim_l.saturating_add(stats[lo].1);
        lo += 1;
    }
    while lo + 1 < hi && bad_terminal(hi - 1, hi - 2) {
        trim_r = trim_r.saturating_add(stats[hi - 1].1);
        hi -= 1;
    }
    if lo == 0 && hi == n_spans {
        return false;
    }
    aln.spans = aln.spans[lo..hi].to_vec();
    aln.junctions = aln.junctions[lo..hi - 1].to_vec();
    aln.start = aln.spans[0].start;
    aln.end = aln.spans[aln.spans.len() - 1].end;
    aln.q_start = aln.q_start.saturating_add(trim_l);
    aln.q_end = aln.q_end.saturating_sub(trim_r).max(aln.q_start);
    true
}

fn has_zero_m_terminal_span(cigar: &[u32]) -> bool {
    let first_has_m = cigar
        .iter()
        .take_while(|&&w| (w & 0xF) != CIGAR_OP_N)
        .any(|&w| (w & 0xF) == CIGAR_OP_M && (w >> 4) > 0);
    let last_has_m = cigar
        .iter()
        .rev()
        .take_while(|&&w| (w & 0xF) != CIGAR_OP_N)
        .any(|&w| (w & 0xF) == CIGAR_OP_M && (w >> 4) > 0);
    !first_has_m || !last_has_m
}

/// Snap each unannotated junction independently to the closest annotated intron within `SNAP_BP`
/// (plus any `D` run flanking its `N`), keeping each snap only if the re-aligned DP score does not
/// drop. Per-junction evaluation prevents a good snap from overwriting a true novel splice site.
pub(crate) fn snap_junctions_to_annotation(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &mut LongReadAlignment,
) -> bool {
    if aln.junctions.is_empty()
        || chr.annotated_donors.is_empty()
        || aln.spans.len() != aln.junctions.len() + 1
    {
        return false;
    }
    let mut changed = replace_diverged_internal_exons(chr, oriented, aln);
    let flank_dels = intron_flank_deletions(&aln.cigar);
    if flank_dels.len() != aln.junctions.len() {
        return changed;
    }
    let cands: Vec<(usize, SnapHit)> = flank_dels
        .iter()
        .enumerate()
        .filter_map(|(k, &(dl, dr))| {
            let (d, a) = (aln.spans[k].end, aln.spans[k + 1].start);
            let lim = (aln.spans[k].start, aln.spans[k + 1].end);
            nearest_annotated_intron(chr, (d, a), (dl, dr), lim).map(|hit| (k, hit))
        })
        .collect();
    for (k, (d2, a2, st)) in cands {
        if k + 1 >= aln.spans.len() {
            continue;
        }
        let (s0, e1) = (aln.spans[k].start, aln.spans[k + 1].end);
        if d2 <= s0 || a2 >= e1 {
            continue;
        }
        let mut trial = aln.clone();
        resize_span(&mut trial.spans[k], s0, d2);
        resize_span(&mut trial.spans[k + 1], a2, e1);
        trial.junctions[k] = CandidateJunction::new(d2, a2, 0, 0, st);
        populate_long_alignment_cigar(&chr.ref_seq, oriented, &mut trial);
        if trial.dp_score >= aln.dp_score {
            *aln = trial;
            changed = true;
        }
    }
    changed
}

/// Replace an unannotated short (`<= 80 bp`) internal exon flanked by two unannotated introns with
/// a matching annotated internal exon between the same flanking exons (`#410`).
fn replace_diverged_internal_exons(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &mut LongReadAlignment,
) -> bool {
    let n = aln.spans.len();
    if n < 3 || aln.junctions.len() + 1 != n || chr.annotated_donors.is_empty() {
        return false;
    }
    let mut changed = false;
    for k in 1..n - 1 {
        let sp = aln.spans[k];
        let ex_len = sp.end.saturating_sub(sp.start);
        let (jl, jr) = (aln.junctions[k - 1], aln.junctions[k]);
        if ex_len > 80
            || is_annotated_exon(chr, sp)
            || is_annotated_intron(chr, jl.donor_pos, jl.acceptor_pos)
            || is_annotated_intron(chr, jr.donor_pos, jr.acceptor_pos)
        {
            continue;
        }
        let (d_ref, a_ref) = (aln.spans[k - 1].end, aln.spans[k + 1].start);
        if let Some(best) =
            best_annotated_internal_replacement(chr, oriented, aln, k, (d_ref, a_ref))
        {
            *aln = best;
            changed = true;
        }
    }
    changed
}

fn best_annotated_internal_replacement(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &LongReadAlignment,
    k: usize,
    (d_ref, a_ref): (u32, u32),
) -> Option<LongReadAlignment> {
    let ex_len = aln.spans[k].end.saturating_sub(aln.spans[k].start);
    let d_idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < d_ref.saturating_sub(16));
    let a_idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < a_ref.saturating_sub(16));
    let mut best: Option<LongReadAlignment> = None;
    for &(d1, a1, st1) in chr.annotated_donors[d_idx..]
        .iter()
        .take_while(|&&(d, _, _)| d <= d_ref.saturating_add(16))
    {
        for &(a2, d2, st2) in chr.annotated_acceptors[a_idx..]
            .iter()
            .take_while(|&&(a, _, _)| a <= a_ref.saturating_add(16))
        {
            if d2 <= a1
                || (d2 - a1).abs_diff(ex_len) > 16
                || d1 <= aln.spans[k - 1].start
                || a2 >= aln.spans[k + 1].end
            {
                continue;
            }
            let mut trial = aln.clone();
            let (s0, e2) = (trial.spans[k - 1].start, trial.spans[k + 1].end);
            resize_span(&mut trial.spans[k - 1], s0, d1);
            trial.spans[k] = AlignedSpan::new(a1, d2, u16::try_from(d2 - a1).unwrap_or(u16::MAX));
            resize_span(&mut trial.spans[k + 1], a2, e2);
            trial.junctions[k - 1] = CandidateJunction::new(d1, a1, 0, 0, st1);
            trial.junctions[k] = CandidateJunction::new(d2, a2, 0, 0, st2);
            populate_long_alignment_cigar(&chr.ref_seq, oriented, &mut trial);
            // Two annotated junctions carry +32 prior over two unannotated ones; +16 is conservative.
            if trial.dp_score + 16 >= aln.dp_score
                && best.as_ref().is_none_or(|b| trial.dp_score > b.dp_score)
            {
                best = Some(trial);
            }
        }
    }
    best
}

fn is_annotated_exon(chr: &IndexedChrom, sp: AlignedSpan) -> bool {
    let has = |sites: &[(u32, u32, SpliceStrand)], pos: u32| {
        sites[sites.partition_point(|&(x, _, _)| x < pos)..]
            .first()
            .is_some_and(|&(x, _, _)| x == pos)
    };
    has(&chr.annotated_acceptors, sp.start) && has(&chr.annotated_donors, sp.end)
}

type SnapHit = (u32, u32, SpliceStrand);

/// Closest annotated `(donor, acceptor)` to an unannotated `(d, a)`; `None` if `(d, a)` is annotated.
fn nearest_annotated_intron(
    chr: &IndexedChrom,
    (d, a): (u32, u32),
    (dl, dr): (u32, u32),
    (span_start, span_end): (u32, u32),
) -> Option<SnapHit> {
    let lo = d.saturating_sub(dl + SNAP_BP);
    let idx = chr.annotated_donors.partition_point(|&(x, _, _)| x < lo);
    let mut best: Option<(u32, SnapHit)> = None;
    for &(d2, a2, st) in chr.annotated_donors[idx..]
        .iter()
        .take_while(|&&(x, _, _)| x <= d + SNAP_BP)
    {
        if (d2, a2) == (d, a) {
            return None;
        }
        let a_ok = a2 + SNAP_BP >= a && a2 <= a + dr + SNAP_BP;
        let dist = d2.abs_diff(d) + a2.abs_diff(a);
        if a_ok && d2 > span_start && a2 < span_end && best.is_none_or(|b| dist < b.0) {
            best = Some((dist, (d2, a2, st)));
        }
    }
    best.map(|b| b.1)
}

/// `(D before, D after)` lengths flanking each `N` op of a packed `CIGAR`.
fn intron_flank_deletions(cigar: &[u32]) -> Vec<(u32, u32)> {
    let del = |op: Option<&u32>| {
        op.filter(|&&o| o & 0xF == CIGAR_OP_D)
            .map_or(0, |&o| o >> 4)
    };
    (0..cigar.len())
        .filter(|&i| cigar[i] & 0xF == CIGAR_OP_N)
        .map(|i| {
            (
                del(i.checked_sub(1).and_then(|j| cigar.get(j))),
                del(cigar.get(i + 1)),
            )
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_cigar::encode_cigar_op;
    use crate::splicing::SpliceStrand;

    #[test]
    fn all_deletion_internal_exon_is_dropped_and_introns_merged() {
        let st = SpliceStrand::Forward;
        let mut aln = LongReadAlignment {
            spans: vec![
                AlignedSpan::new(1_000, 1_100, 100),
                AlignedSpan::new(5_000, 5_011, 0),
                AlignedSpan::new(9_000, 9_100, 100),
            ],
            junctions: vec![
                CandidateJunction::new(1_100, 5_000, 100, 0, st),
                CandidateJunction::new(5_011, 9_000, 0, 100, st),
            ],
            ..LongReadAlignment::default()
        };
        let ops = [
            (100, CIGAR_OP_M),
            (3_900, CIGAR_OP_N),
            (11, CIGAR_OP_D),
            (3_989, CIGAR_OP_N),
            (100, CIGAR_OP_M),
        ];
        aln.cigar = ops.iter().map(|&(l, o)| encode_cigar_op(l, o)).collect();
        let kept = aln.clone();
        let chr = IndexedChrom::default();
        assert!(drop_unsupported_internal_exons(&chr, &mut aln));
        assert_eq!((aln.spans.len(), aln.junctions.len()), (2, 1));
        assert_eq!(
            (aln.junctions[0].donor_pos, aln.junctions[0].acceptor_pos),
            (1_100, 9_000)
        );
        // A supported 12-bp micro-exon (12 `M`) is kept.
        let mut micro = kept;
        micro.cigar[2] = encode_cigar_op(12, CIGAR_OP_M);
        assert!(!drop_unsupported_internal_exons(&chr, &mut micro.clone()));
        // An annotated 11-bp exon is kept even when the read aligns it poorly.
        let st2 = SpliceStrand::Forward;
        let ann = IndexedChrom {
            annotated_donors: vec![(1_100, 5_000, st2), (5_011, 9_000, st2)],
            annotated_acceptors: vec![(5_000, 1_100, st2), (9_000, 5_011, st2)],
            ..IndexedChrom::default()
        };
        micro.cigar[2] = encode_cigar_op(11, CIGAR_OP_D);
        assert!(!drop_unsupported_internal_exons(&ann, &mut micro));
    }

    #[test]
    fn deletion_shifted_junction_snaps_to_annotated_intron() {
        // Exon1 g[1000..1200], intron 1200..3000, exon2 g[3000..3200]; read = exact spliced copy.
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let g: Vec<u8> = (0..5_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                match x & 3 {
                    0 => b'A',
                    1 => b'C',
                    2 => b'G',
                    _ => b'T',
                }
            })
            .collect();
        let read = [&g[1000..1200], &g[3000..3200]].concat();
        let st = SpliceStrand::Forward;
        let chr = IndexedChrom {
            ref_seq: g,
            annotated_donors: vec![(1200, 3000, st)],
            annotated_acceptors: vec![(3000, 1200, st)],
            ..IndexedChrom::default()
        };
        // Chain placed the donor 6 bp late: exon1 over-extends into the intron.
        let mut aln = LongReadAlignment {
            spans: vec![
                AlignedSpan::new(1000, 1206, 206),
                AlignedSpan::new(3000, 3200, 200),
            ],
            junctions: vec![CandidateJunction::new(1206, 3000, 206, 200, st)],
            q_end: 400,
            ..LongReadAlignment::default()
        };
        populate_long_alignment_cigar(&chr.ref_seq, &read, &mut aln);
        assert!(snap_junctions_to_annotation(&chr, &read, &mut aln));
        let j = aln.junctions[0];
        assert_eq!((j.donor_pos, j.acceptor_pos), (1200, 3000));
        assert_eq!(
            aln.cigar,
            vec![
                encode_cigar_op(200, CIGAR_OP_M),
                encode_cigar_op(1800, CIGAR_OP_N),
                encode_cigar_op(200, CIGAR_OP_M)
            ]
        );
        // Already annotated: nothing to snap.
        assert!(!snap_junctions_to_annotation(&chr, &read, &mut aln));
    }

    #[test]
    fn zero_m_and_chimeric_terminal_exons_are_pruned() {
        let mut ref_seq = vec![b'A'; 10_000];
        for (i, b) in ref_seq.iter_mut().enumerate() {
            *b = b"ACGT"[i & 3];
        }
        let read: Vec<u8> = ref_seq[1_000..1_106]
            .iter()
            .copied()
            .chain(std::iter::repeat_n(b'A', 12))
            .collect();
        let st = SpliceStrand::Unknown;
        let mut aln = LongReadAlignment {
            start: 1_000,
            end: 5_285,
            q_start: 0,
            q_end: 106,
            spans: vec![
                AlignedSpan::new(1_000, 1_111, 106),
                AlignedSpan::new(5_278, 5_285, 0),
            ],
            junctions: vec![CandidateJunction::new(1_111, 5_278, 106, 0, st)],
            cigar: vec![
                encode_cigar_op(106, CIGAR_OP_M),
                encode_cigar_op(5, CIGAR_OP_D),
                encode_cigar_op(4_167, CIGAR_OP_N),
                encode_cigar_op(7, CIGAR_OP_D),
                encode_cigar_op(12, CIGAR_OP_S),
            ],
            ..LongReadAlignment::default()
        };
        let chr = IndexedChrom {
            ref_seq: ref_seq.clone(),
            ..IndexedChrom::default()
        };
        assert!(drop_unsupported_terminal_exons(&chr, &read, &mut aln));
        assert_eq!((aln.spans.len(), aln.junctions.len()), (1, 0));
        assert_eq!((aln.start, aln.end), (1_000, 1_111));
    }

    #[test]
    fn chimeric_high_error_terminal_exon_is_pruned() {
        let ref_seq: Vec<u8> = (0..10_000).map(|i| b"ACGT"[i & 3]).collect();
        let chr = IndexedChrom {
            ref_seq: ref_seq.clone(),
            ..IndexedChrom::default()
        };
        let mut chim_read = ref_seq[1_000..1_100].to_vec();
        chim_read.extend(
            ref_seq[6_000..6_040]
                .iter()
                .map(|&b| if b == b'A' { b'T' } else { b'A' }),
        );
        let mut chim = LongReadAlignment {
            start: 1_000,
            end: 6_040,
            q_start: 0,
            q_end: 140,
            spans: vec![
                AlignedSpan::new(1_000, 1_100, 100),
                AlignedSpan::new(6_000, 6_040, 20),
            ],
            junctions: vec![CandidateJunction::new(
                1_100,
                6_000,
                100,
                20,
                SpliceStrand::Unknown,
            )],
            cigar: vec![
                encode_cigar_op(100, CIGAR_OP_M),
                encode_cigar_op(4_900, CIGAR_OP_N),
                encode_cigar_op(40, CIGAR_OP_M),
            ],
            ..LongReadAlignment::default()
        };
        assert!(drop_unsupported_terminal_exons(&chr, &chim_read, &mut chim));
        assert_eq!(
            (chim.spans.len(), chim.junctions.len(), chim.q_end),
            (1, 0, 100)
        );
    }

    #[test]
    fn dropped_mini_exon_strand_per_junction_snap_and_near_start_offset() {
        let (mut g, mut x) = (vec![b'A'; 5_000], 0x517c_c1b7_2722_0a95u64);
        for b in &mut g {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            *b = b"ACGT"[(x & 3) as usize];
        }
        for (p, m) in [
            (1100, &b"GT"[..]),
            (2498, b"AG"),
            (2700, b"GTCAGT"),
            (3498, b"AG"),
        ] {
            g[p..p + m.len()].copy_from_slice(m);
        }
        let st = SpliceStrand::Forward;
        let chr = IndexedChrom {
            ref_seq: g.clone(),
            annotated_donors: vec![(1100, 2500, st), (2700, 3500, st)],
            annotated_acceptors: vec![(2500, 1100, st), (3500, 2700, st)],
            ..IndexedChrom::default()
        };
        let sp = AlignedSpan::new;
        let jc = CandidateJunction::new;
        let mut drop_aln = LongReadAlignment {
            spans: vec![sp(1000, 1100, 100), sp(1800, 1808, 0), sp(2500, 2600, 100)],
            junctions: vec![
                jc(1100, 1800, 100, 0, st),
                jc(1808, 2500, 0, 100, SpliceStrand::Unknown),
            ],
            cigar: [(100, 0), (700, 3), (8, 2), (692, 3), (100, 0)]
                .map(|(l, o)| encode_cigar_op(l, o))
                .to_vec(),
            ..Default::default()
        };
        assert!(drop_unsupported_internal_exons(&chr, &mut drop_aln));
        assert_eq!(drop_aln.junctions[0].strand, st);
        let read = [&g[900..1100], &g[2500..2704], &g[3500..3700]].concat();
        let mut snap = LongReadAlignment {
            spans: vec![sp(900, 1106, 206), sp(2500, 2704, 204), sp(3500, 3700, 200)],
            junctions: vec![jc(1106, 2500, 206, 204, st), jc(2704, 3500, 204, 200, st)],
            q_end: u32::try_from(read.len()).unwrap_or(0),
            ..Default::default()
        };
        populate_long_alignment_cigar(&chr.ref_seq, &read, &mut snap);
        assert!(snap_junctions_to_annotation(&chr, &read, &mut snap));
        let js: Vec<_> = snap
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(js, [(1100, 2500), (2704, 3500)]);
        let _ = crate::aligner_long_chain::find_exon_a_end_q_offset(
            &g[..30],
            b"CCCCCCCCCCCCCCCC",
            &sp(0, 14, 14),
            14,
        );
    }
}
