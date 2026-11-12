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
    CIGAR_OP_D, CIGAR_OP_M, CIGAR_OP_N, populate_long_alignment_cigar, resize_span,
};
use crate::splicing::{AlignedSpan, CandidateJunction};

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
    for k in (0..n).filter(|&k| keep(k)) {
        if let Some(prev) = spans.last().copied() {
            let st = aln.junctions[k - 1].strand;
            juncs.push(CandidateJunction::new(
                prev.end,
                aln.spans[k].start,
                0,
                0,
                st,
            ));
        }
        spans.push(aln.spans[k]);
    }
    (aln.spans, aln.junctions) = (spans, juncs);
    true
}

/// Snap every unannotated junction to the closest annotated intron within `SNAP_BP` (plus any `D` run
/// flanking its `N`), re-align once, and keep the result only if the DP score does not drop.
pub(crate) fn snap_junctions_to_annotation(
    chr: &IndexedChrom,
    oriented: &[u8],
    aln: &mut LongReadAlignment,
) -> bool {
    let flank_dels = intron_flank_deletions(&aln.cigar);
    if aln.junctions.is_empty()
        || chr.annotated_donors.is_empty()
        || flank_dels.len() != aln.junctions.len()
        || aln.spans.len() != aln.junctions.len() + 1
    {
        return false;
    }
    let mut trial = aln.clone();
    let mut changed = false;
    for (k, &(dl, dr)) in flank_dels.iter().enumerate() {
        let (d, a) = (trial.spans[k].end, trial.spans[k + 1].start);
        let lim = (trial.spans[k].start, trial.spans[k + 1].end);
        if let Some((d2, a2, st)) = nearest_annotated_intron(chr, (d, a), (dl, dr), lim) {
            let (s0, e1) = lim;
            resize_span(&mut trial.spans[k], s0, d2);
            resize_span(&mut trial.spans[k + 1], a2, e1);
            trial.junctions[k] = CandidateJunction::new(d2, a2, 0, 0, st);
            changed = true;
        }
    }
    if !changed {
        return false;
    }
    populate_long_alignment_cigar(&chr.ref_seq, oriented, &mut trial);
    let keep = trial.dp_score >= aln.dp_score;
    if keep {
        *aln = trial;
    }
    keep
}

fn is_annotated_exon(chr: &IndexedChrom, sp: AlignedSpan) -> bool {
    let has = |sites: &[(u32, u32, crate::splicing::SpliceStrand)], pos: u32| {
        sites[sites.partition_point(|&(x, _, _)| x < pos)..]
            .first()
            .is_some_and(|&(x, _, _)| x == pos)
    };
    has(&chr.annotated_acceptors, sp.start) && has(&chr.annotated_donors, sp.end)
}

type SnapHit = (u32, u32, crate::splicing::SpliceStrand);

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
}
