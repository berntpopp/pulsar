//! Annotation-blind second opinion on the long-read locus choice (`#365`).
//!
//! Annotation adds seed evidence only at annotated loci: transcript-window anchors (and their chain
//! bonus), the GTF intron discount, and the exon-only dense `k = 15` table; `junction_neutral_rank`
//! instead charges every true intron the novel cost, which favours an intronless processed copy. A
//! read can then lose its true locus to a copy that aligns worse. The loci are re-ranked on genomic
//! seeds alone with annotation-neutral costs (and, under `neutral_rank`, with the full annotation);
//! when a re-ranking winner lies elsewhere, both are aligned and it replaces the winner only with
//! strictly fewer exact edits plus unaligned read bases. Annotation stays a tie-breaker.

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, OrientedSeedHit};
use crate::aligner_long_cand::{chain_candidate, rechain_precise};
use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, orient_seq, poly_tail_bounds,
    populate_long_alignment_cigar,
};
use crate::aligner_long_locus::{
    Cand, Locus, chain_locus, drop_shared_exon_runner_ups, extend_candidate_loci,
};

/// Largest edit advantage credited to `MAPQ` (2 x 30 = the `MAPQ` cap of 60).
const MAX_EDIT_GAP: u64 = 30;

/// Score gap within which a re-ranking's runner-up still counts as a near tie of its winner.
const NEAR_TIE: i32 = 30;

/// A re-ranking's winner with its score, the runner-up score of that ranking, and the runner-up
/// candidate itself (compared when the winner is the chain-score winner's locus).
pub(crate) struct Alt {
    cand: Cand,
    score: i32,
    runner_up: i32,
    next: Option<Cand>,
}

/// Highest-scoring candidate (first wins ties) with the best other score (`0` floor) and candidate.
fn top_with_runner_up(cands: Vec<(Cand, i32)>) -> Option<Alt> {
    let mut ranked: Vec<(i32, usize, Cand)> = cands
        .into_iter()
        .enumerate()
        .map(|(i, (c, s))| (s, i, c))
        .collect();
    ranked.sort_unstable_by_key(|&(s, i, _)| (core::cmp::Reverse(s), i));
    let mut it = ranked.into_iter();
    let (score, _, cand) = it.next()?;
    let next = it.next();
    let runner_up = next.as_ref().map_or(0, |n| n.0.max(0));
    Some(Alt {
        cand,
        score,
        runner_up,
        next: next.map(|n| n.2),
    })
}

/// Genomic seeds without transcript-window hits and the loci they rank (`loci` plus their top loci);
/// `None` when the read touched no annotation-derived seed or only one locus is in play.
pub(crate) fn blind_loci(
    (hits, n_primary): (&[OrientedSeedHit], usize),
    loci: &[Locus],
    cfg: &AlignConfig,
) -> Option<(Vec<OrientedSeedHit>, Vec<Locus>)> {
    let genomic = hits.get(..n_primary).unwrap_or(hits);
    if n_primary >= hits.len() && !genomic.iter().any(|h| h.anchor.is_vwin) {
        return None;
    }
    let blind: Vec<OrientedSeedHit> = genomic
        .iter()
        .filter(|h| !h.anchor.is_vwin)
        .copied()
        .collect();
    let all = extend_candidate_loci(loci.to_vec(), &blind, cfg.max_intron_len);
    (all.len() >= 2).then_some((blind, all))
}

/// Winner of the [`blind_loci`] chained on those seeds with annotation-neutral intron costs.
pub(crate) fn blind_proposal(
    index: &VariantSplicedIndex,
    oriented: [&[u8]; 2],
    (blind, all): (Vec<OrientedSeedHit>, Vec<Locus>),
    cfg: &AlignConfig,
) -> Option<Alt> {
    let mut neutral = *cfg;
    neutral.junction.neutral_rank = true;
    let mut ranked: Vec<Cand> = Vec::with_capacity(all.len());
    for window in all {
        let read = oriented[usize::from(window.1)];
        ranked.extend(chain_locus(
            index,
            read,
            (&blind, window),
            &ranked,
            &neutral,
        ));
    }
    drop_shared_exon_runner_ups(&mut ranked);
    top_with_runner_up(
        ranked
            .into_iter()
            .map(|c| {
                let s = c.0.chain_score;
                (c, s)
            })
            .collect(),
    )
}

/// `true` when [`annotated_proposal`] can propose: `neutral_rank`, two or more candidates, and
/// some candidate carries transcript-window anchors.
pub(crate) fn annotated_ready(cands: &[Cand], cfg: &AlignConfig) -> bool {
    cfg.junction.neutral_rank
        && cands.len() >= 2
        && cands.iter().any(|(_, a)| a.iter().any(|x| x.is_vwin))
}

/// Under `neutral_rank`: the winner of the same candidates scored with the full annotation discount
/// (`None` unless some candidate carries transcript-window anchors).
pub(crate) fn annotated_proposal(
    index: &VariantSplicedIndex,
    oriented: [&[u8]; 2],
    cands: &[Cand],
    cfg: &AlignConfig,
) -> Option<Alt> {
    if !annotated_ready(cands, cfg) {
        return None;
    }
    let mut full = *cfg;
    full.junction.neutral_rank = false;
    let ranked = cands
        .iter()
        .filter_map(|(a, anchors)| {
            let x = chain_candidate(
                index,
                oriented[usize::from(a.is_rc)],
                anchors,
                (a.chrom_id, a.is_rc, false),
                &full,
            )?;
            let s = x.chain_score;
            Some(((x, anchors.clone()), s))
        })
        .collect();
    top_with_runner_up(ranked)
}

/// Edits of the exact (`CIGAR`) alignment (crediting indexed VCF ALT alleles, `#383`) plus read
/// bases left unaligned outside poly(A/T) tails; populates `aln` in place so the winner can skip
/// a second `CIGAR` DP pass.
fn base_cost(index: &VariantSplicedIndex, oriented: &[u8], aln: &mut LongReadAlignment) -> u64 {
    let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) else {
        return u64::MAX;
    };
    let (r0, re) = poly_tail_bounds(oriented);
    populate_long_alignment_cigar(&chr.ref_seq, oriented, aln);
    let alt_credit = count_cigar_alt_matches(chr, oriented, aln);
    let clip = (aln.q_start as usize).saturating_sub(r0) + re.saturating_sub(aln.q_end as usize);
    u64::from(aln.nm.saturating_sub(alt_credit)) + clip as u64
}

/// Count CIGAR `M` mismatches against `ref_seq` that match an indexed VCF ALT base (`#383`).
fn count_cigar_alt_matches(chr: &IndexedChrom, oriented: &[u8], aln: &LongReadAlignment) -> u32 {
    if !chr.has_alt() || aln.spans.is_empty() {
        return 0;
    }
    let (mut credit, mut q_idx, mut span_idx) = (0u32, 0usize, 0usize);
    let mut g_pos = aln.spans[0].start;
    for &word in &aln.cigar {
        let (len, op) = (word >> 4, word & 0xF);
        match op {
            CIGAR_OP_S | CIGAR_OP_I => q_idx += len as usize,
            CIGAR_OP_D => g_pos = g_pos.saturating_add(len),
            CIGAR_OP_N => {
                span_idx += 1;
                g_pos = aln
                    .spans
                    .get(span_idx)
                    .map_or(g_pos.saturating_add(len), |s| s.start);
            }
            CIGAR_OP_M => {
                let end = g_pos.saturating_add(len);
                let lo = chr.alt_bases.partition_point(|&(p, _)| p < g_pos);
                for &(p, ab) in &chr.alt_bases[lo..] {
                    if p >= end {
                        break;
                    }
                    let q = q_idx + (p - g_pos) as usize;
                    if let (Some(&qb), Some(&rb)) = (oriented.get(q), chr.ref_seq.get(p as usize))
                        && !qb.eq_ignore_ascii_case(&rb)
                        && qb.eq_ignore_ascii_case(&ab)
                    {
                        credit += 1;
                    }
                }
                q_idx += len as usize;
                g_pos = end;
            }
            _ => {}
        }
    }
    credit
}

fn same_locus(a: &LongReadAlignment, b: &LongReadAlignment) -> bool {
    a.chrom_id == b.chrom_id && a.is_rc == b.is_rc && a.start < b.end && b.start < a.end
}

/// The candidate of `cands` that covers the most of the read at the locus of `c`, else `c`. In gene
/// families few seeds are left without the annotation, and a sparse chain would lose on its clips and
/// gaps. A candidate with fewer than `min_junctions` is not taken: on a noisy read an intronless
/// processed copy has fewer errors only because it has no junctions to get wrong.
fn fullest_at_locus(cands: &[Cand], c: Cand, min_junctions: usize) -> Cand {
    let q_len = |a: &LongReadAlignment| a.q_end.saturating_sub(a.q_start);
    let full = cands
        .iter()
        .filter(|(a, _)| same_locus(a, &c.0) && q_len(a) >= q_len(&c.0))
        .filter(|(a, _)| a.junctions.len() >= min_junctions)
        .max_by_key(|(a, _)| q_len(a));
    full.cloned().unwrap_or(c)
}

/// Picked alignment (`(aln, pre_cigar_q_len, cigar_ready)`), runner-up score for `MAPQ`, and the
/// query span `(q_start, q_end)` of the chain-score winner before any switch.
pub(crate) type Picked = (
    Option<(LongReadAlignment, u32, bool)>,
    i32,
    Option<(u32, u32)>,
);

/// The chain-score winner of `cands` (precisely re-chained) and the runner-up score for `MAPQ`
/// (`2 x` score gap), arbitrated against `alts`. Two switch paths, both only with strictly lower
/// [`base_cost`] (dual-allele aware for indexed VCF SNPs, `#383`):
/// 1. a re-ranking winner on another locus; `MAPQ` gap = min(edit advantage, its ranking lead);
/// 2. when the re-ranking winner is the chain-score winner's own locus, that ranking's runner-up if it
///    trails by `<= NEAR_TIE`; `MAPQ` gap 0 (`MAPQ` 1), as the ranking itself preferred the old winner.
///
/// An alternative that ties or loses on cost caps the winner's `MAPQ` gap at the cost difference.
pub(crate) fn pick_with_blind_check(
    index: &VariantSplicedIndex,
    (seq, rc_cache): (&[u8], &mut Option<Vec<u8>>),
    mut cands: Vec<Cand>,
    alts: Vec<Alt>,
    (cfg, emit_cigar): (&AlignConfig, bool),
) -> Picked {
    let mut w: Option<usize> = None;
    for (i, c) in cands.iter().enumerate() {
        if w.is_none_or(|j| c.0.chain_score > cands[j].0.chain_score) {
            w = Some(i);
        }
    }
    let Some(w) = w else {
        return (None, 0, None);
    };
    let best_score = cands[w].0.chain_score;
    let tied = cands
        .iter()
        .filter(|c| c.0.chain_score == best_score)
        .count();
    let second = (0..cands.len())
        .filter(|&i| i != w)
        .map(|i| cands[i].0.chain_score)
        .fold(0, i32::max);
    let mut win = rechain_precise(index, seq, core::mem::take(&mut cands[w]), cfg);
    win.num_hits = u8::try_from(tied).unwrap_or(u8::MAX).max(1);
    let (span, win_qlen) = (
        Some((win.q_start, win.q_end)),
        win.q_end.saturating_sub(win.q_start),
    );
    // (candidate, its lead in its ranking): switch path 1, else path 2 (lead 0); deduplicate by
    // locus so identical second-opinion proposals never double-count `num_hits` (#417).
    let mut others: Vec<(Cand, i32)> = Vec::new();
    for a in alts {
        let lead = a.score.saturating_sub(a.runner_up);
        let picked = if same_locus(&a.cand.0, &win) {
            a.next
                .filter(|n| lead <= NEAR_TIE && !same_locus(&n.0, &win))
                .map(|n| (n, 0))
        } else {
            Some((a.cand, lead))
        };
        if let Some((cand, ld)) = picked {
            let cand = fullest_at_locus(&cands, cand, win.junctions.len());
            if let Some(prev) = others.iter_mut().find(|(p, _)| same_locus(&p.0, &cand.0)) {
                prev.1 = prev.1.max(ld);
            } else {
                others.push((cand, ld));
            }
        }
    }
    if others.is_empty() {
        return (Some((win, win_qlen, false)), second, span);
    }
    let rev = rc_cache.get_or_insert_with(|| orient_seq(seq, true).into_owned());
    let oriented = [seq, rev.as_slice()];
    arbitrate_others(
        index,
        oriented,
        (win, win_qlen, second, span),
        others,
        (cfg, emit_cigar),
    )
}

fn arbitrate_others(
    index: &VariantSplicedIndex,
    oriented: [&[u8]; 2],
    (win, win_qlen, second, span): (LongReadAlignment, u32, i32, Option<(u32, u32)>),
    others: Vec<(Cand, i32)>,
    (cfg, emit_cigar): (&AlignConfig, bool),
) -> Picked {
    let (mut win_pop, mut win_cost) = (None::<LongReadAlignment>, None::<u64>);
    let (mut best, mut min_cost, mut win_ties) = (
        None::<(LongReadAlignment, u32, u64, i32, u8)>,
        u64::MAX,
        0u8,
    );
    for (cand, lead) in others {
        let mut aln = rechain_precise(index, oriented[0], cand, cfg);
        let wc = *win_cost.get_or_insert_with(|| {
            let dst = win_pop.insert(win.clone());
            base_cost(index, oriented[usize::from(dst.is_rc)], dst)
        });
        let qlen = aln.q_end.saturating_sub(aln.q_start);
        let c = if emit_cigar {
            base_cost(index, oriented[usize::from(aln.is_rc)], &mut aln)
        } else {
            base_cost(index, oriented[usize::from(aln.is_rc)], &mut aln.clone())
        };
        min_cost = min_cost.min(c);
        win_ties = win_ties.saturating_add(u8::from(c == wc));
        if c < wc {
            match &mut best {
                Some(b) if c == b.2 => b.4 = b.4.saturating_add(1),
                Some(b) if c > b.2 => {}
                _ => best = Some((aln, qlen, c, lead, 1)),
            }
        }
    }
    let Some(wc) = win_cost.filter(|_| min_cost != u64::MAX) else {
        return (Some((win, win_qlen, false)), second, span);
    };
    let gap = |d: u64| i32::try_from(d.min(MAX_EDIT_GAP)).unwrap_or(0);
    if let Some((mut aln, qlen, c, lead, ties)) = best {
        let margin = gap(wc - c).min(lead).max(0);
        let runner_up = aln.chain_score.saturating_sub(margin);
        aln.num_hits = ties.max(1);
        return (Some((aln, qlen, emit_cigar)), runner_up, span);
    }
    let runner_up = second.max(
        win.chain_score
            .saturating_sub(gap(min_cost.saturating_sub(wc))),
    );
    let (mut out_win, ready) = win_pop
        .filter(|_| emit_cigar)
        .map_or((win, false), |w_p| (w_p, true));
    out_win.num_hits = out_win.num_hits.max(1u8.saturating_add(win_ties));
    (Some((out_win, win_qlen, ready)), runner_up, span)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::IndexContig;
    use crate::aligner_long_chain::LongAnchor;
    use crate::splicing::AlignedSpan;

    fn make_cand(start: u32, end: u32, score: i32, is_rc: bool) -> Cand {
        let len = u16::try_from(end - start).unwrap_or(0);
        let aln = LongReadAlignment {
            chrom_id: 0,
            is_rc,
            start,
            end,
            q_start: 0,
            q_end: end - start,
            chain_score: score,
            spans: vec![AlignedSpan::new(start, end, len)],
            ..LongReadAlignment::default()
        };
        let anchor = LongAnchor {
            r_pos: 0,
            g_pos: start,
            is_vwin: false,
            len: 21,
        };
        (aln, vec![anchor])
    }

    fn check_arbitration(
        idx: &VariantSplicedIndex,
        read: &[u8],
        (win_pos, alt_pos): (u32, u32),
        is_rc: bool,
    ) {
        let cfg = AlignConfig::default();
        let run = |emit_cigar: bool| {
            let mut rc = None;
            let alt = Alt {
                cand: make_cand(alt_pos, alt_pos + 120, 40, is_rc),
                score: 40,
                runner_up: 10,
                next: None,
            };
            pick_with_blind_check(
                idx,
                (read, &mut rc),
                vec![make_cand(win_pos, win_pos + 120, 50, is_rc)],
                vec![alt],
                (&cfg, emit_cigar),
            )
        };
        let (p_on, ru_on, sp_on) = run(true);
        let (p_off, ru_off, sp_off) = run(false);
        assert_eq!((ru_on, sp_on), (ru_off, sp_off));
        let (aln_on, q_on, ready_on) = p_on.expect("emit_cigar=true winner");
        let (mut aln_off, q_off, ready_off) = p_off.expect("emit_cigar=false winner");
        assert_eq!((aln_on.start, q_on, ready_on), (600, 120, true));
        assert_eq!((aln_off.start, q_off, ready_off), (600, 120, false));
        assert_eq!(aln_off.cigar.len(), 0);
        let oriented = orient_seq(read, is_rc);
        populate_long_alignment_cigar(&idx.chroms[0].ref_seq, &oriented, &mut aln_off);
        assert_eq!(aln_on, aln_off);
    }

    #[test]
    fn cigar_ready_matches_fresh_populate_for_kept_and_switched_winners() {
        let mut ref_seq = vec![b'A'; 1_200];
        let pat = b"ACGTACGTACGTTGCATGCATGCA";
        for i in 0..120 {
            ref_seq[100 + i] = pat[i % pat.len()];
            ref_seq[600 + i] = pat[i % pat.len()];
        }
        let read = ref_seq[600..720].to_vec();
        let rc_read = orient_seq(&read, true).into_owned();
        for off in [10, 40, 70, 100] {
            ref_seq[100 + off] = if ref_seq[100 + off] == b'A' {
                b'C'
            } else {
                b'A'
            };
        }
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        check_arbitration(&idx, &read, (100, 600), false); // fwd: alt switches in
        check_arbitration(&idx, &read, (600, 100), false); // fwd: chain winner kept
        check_arbitration(&idx, &rc_read, (100, 600), true); // rev: alt switches in
        check_arbitration(&idx, &rc_read, (600, 100), true); // rev: chain winner kept
    }

    #[test]
    fn mixed_strand_and_variant_skip_arbitration_match_fresh_populate() {
        let mut ref_seq = vec![b'A'; 1_200];
        let pat = b"ACGTACGTACGTTGCATGCATGCA";
        for i in 0..120 {
            (ref_seq[100 + i], ref_seq[600 + i]) = (pat[i % pat.len()], pat[i % pat.len()]);
        }
        let fwd_read = ref_seq[600..720].to_vec();
        let rc_copy = orient_seq(&fwd_read, true).into_owned();
        ref_seq[600..720].copy_from_slice(&rc_copy);
        for off in [10, 40, 70] {
            ref_seq[100 + off] = if ref_seq[100 + off] == b'A' {
                b'C'
            } else {
                b'A'
            };
        }
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        let cfg = AlignConfig::default();
        let run = |index: &VariantSplicedIndex, emit_cigar: bool| {
            let mut cache = None;
            let alt = Alt {
                cand: make_cand(600, 720, 40, true),
                score: 40,
                runner_up: 10,
                next: None,
            };
            pick_with_blind_check(
                index,
                (&fwd_read, &mut cache),
                vec![make_cand(100, 220, 50, false)],
                vec![alt],
                (&cfg, emit_cigar),
            )
        };
        let ((p_on, ru_on, _), (p_off, ru_off, _)) = (run(&idx, true), run(&idx, false));
        assert_eq!(ru_on, ru_off);
        let (aln_on, _, ready_on) = p_on.expect("mixed-strand winner");
        let (mut aln_off, _, ready_off) = p_off.expect("mixed-strand unpopulated winner");
        assert!(aln_on.is_rc && ready_on && !ready_off && aln_on.start == 600);
        populate_long_alignment_cigar(&idx.chroms[0].ref_seq, &rc_copy, &mut aln_off);
        assert_eq!(aln_on, aln_off);
    }

    #[test]
    fn dual_allele_base_cost_wins_arbitration_with_indexed_vcf_snps() {
        let mut ref_seq = vec![b'A'; 1_200];
        let pat = b"ACGTACGTACGTTGCATGCATGCA";
        for i in 0..120 {
            (ref_seq[100 + i], ref_seq[600 + i]) = (pat[i % pat.len()], pat[i % pat.len()]);
        }
        let mut alt_read = ref_seq[600..720].to_vec();
        let rc_copy = orient_seq(&alt_read, true).into_owned();
        ref_seq[600..720].copy_from_slice(&rc_copy);
        let flip = |b: u8| if b == b'A' { b'T' } else { b'A' };
        let mut alt_bases = Vec::new();
        for off in [15usize, 45, 75] {
            let g_pos = 600 + (119 - off);
            let snp_alt = flip(ref_seq[g_pos]);
            alt_bases.push((u32::try_from(g_pos).unwrap_or(0), snp_alt));
            alt_read[off] = orient_seq(&[snp_alt], true)[0];
        }
        alt_bases.sort_unstable_by_key(|&(p, _)| p);
        ref_seq[100..220].copy_from_slice(&alt_read);
        ref_seq[130] = flip(ref_seq[130]);
        let mut idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        idx.chroms[0].alt_bases = alt_bases;
        let cfg = AlignConfig::default();
        let mut cache = None;
        let alt = Alt {
            cand: make_cand(600, 720, 40, true),
            score: 40,
            runner_up: 10,
            next: None,
        };
        let (aln_var, _, ready_var) = pick_with_blind_check(
            &idx,
            (&alt_read, &mut cache),
            vec![make_cand(100, 220, 50, false)],
            vec![alt],
            (&cfg, true),
        )
        .0
        .expect("dual-allele winner");
        assert_eq!((aln_var.start, ready_var), (600, true));
    }

    #[test]
    fn duplicate_alt_proposals_at_same_locus_keep_exact_num_hits() {
        let mut ref_seq = vec![b'C'; 1_000];
        let read: Vec<u8> = (0..120).map(|i| b"ACGT"[(i * 7 + 3) & 3]).collect();
        ref_seq[600..720].copy_from_slice(&read);
        ref_seq[100..220].copy_from_slice(&read);
        ref_seq[140] = if ref_seq[140] == b'A' { b'T' } else { b'A' };
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        let cfg = AlignConfig::default();
        let mut cache = None;
        let mk_alt = |runner_up| Alt {
            cand: make_cand(600, 720, 45, false),
            score: 45,
            runner_up,
            next: None,
        };
        // Two proposals naming the same better locus must keep `num_hits == 1`, not 2.
        let (aln, _, _) = pick_with_blind_check(
            &idx,
            (&read, &mut cache),
            vec![make_cand(100, 220, 50, false)],
            vec![mk_alt(35), mk_alt(15)],
            (&cfg, true),
        )
        .0
        .expect("unique winner");
        assert_eq!((aln.start, aln.num_hits), (600, 1));
        // Two proposals tying the winner must count 2 hits total, not 3.
        let mut tied_ref = idx.chroms[0].ref_seq.clone();
        tied_ref[140] = read[40];
        let tied_idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: tied_ref,
            }],
            &[],
            &[],
        );
        let (tied_aln, _, _) = pick_with_blind_check(
            &tied_idx,
            (&read, &mut cache),
            vec![make_cand(100, 220, 50, false)],
            vec![mk_alt(35), mk_alt(15)],
            (&cfg, true),
        )
        .0
        .expect("tied winner");
        assert_eq!((tied_aln.start, tied_aln.num_hits), (100, 2));
    }

    /// A proposal chained from few seeds is compared by the full candidate of its locus, so the exact
    /// copy wins over a diverged one with the higher chain score.
    #[test]
    fn partial_proposal_is_compared_by_the_full_candidate_of_its_locus() {
        let mut x = 0x2545_F491u32;
        let mut ref_seq: Vec<u8> = (0..1_500)
            .map(|_| {
                x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[(x >> 30) as usize]
            })
            .collect();
        // Exact copy: two exons. Diverged copy at 100: no intron, one mismatch.
        ref_seq[680..682].copy_from_slice(b"GT");
        ref_seq[998..1_000].copy_from_slice(b"AG");
        let read = [&ref_seq[600..680], &ref_seq[1_000..1_080]].concat();
        ref_seq[100..260].copy_from_slice(&read);
        ref_seq[140] = if ref_seq[140] == b'A' { b'T' } else { b'A' };
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        // The proposal has seeds in the second exon only.
        let mut partial = make_cand(1_000, 1_080, 30, false);
        (partial.0.q_start, partial.0.q_end, partial.1[0].r_pos) = (80, 160, 80);
        let mut full = make_cand(600, 1_080, 45, false);
        full.0.q_end = 160;
        full.1.extend_from_slice(&partial.1);
        // `full` has no junctions yet: it does not stand in for a winner with one.
        let kept = fullest_at_locus(core::slice::from_ref(&full), partial.clone(), 1);
        assert_eq!(kept.0.start, 1_000);
        let alt = Alt {
            cand: partial,
            score: 30,
            runner_up: 10,
            next: None,
        };
        let cands = vec![make_cand(100, 260, 50, false), full];
        let cfg = AlignConfig::default();
        let picked =
            pick_with_blind_check(&idx, (&read, &mut None), cands, vec![alt], (&cfg, true));
        let (aln, ..) = picked.0.expect("winner");
        assert_eq!((aln.start, aln.end, aln.nm), (600, 1_080, 0));
    }
}
