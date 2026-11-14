//! Novel junctions that join two annotated splice sites (exon skipping, read-through) at any intron
//! length. The de novo overhang search scans only 16 kb for the overhang k-mer, so a short read
//! crossing a skip or read-through junction with a long intron soft-clips (or is forced into an
//! indel). Here an overhang that starts exactly at an annotated donor (acceptor) is also tested
//! against every annotated acceptor (donor) within `max_intron_len`: the "novel in catalog" class of
//! junctions (SQANTI) that STAR reaches through its long-range seed windows. Anchor, edit and
//! penalty rules are the de novo ones (`>= 12` bp beyond 2.5 kb), so a pairing is only easier to
//! find, never cheaper to accept. The reverse error, an indel placed at an annotated junction
//! where a shifted (novel) site explains the read, is priced in [`price_shift`].
//!
//! Pairing is off for a read with a seed dropped as a high-copy repeat (`CoreContext::pair_sites`):
//! in segmental duplications (NBPF/chr1q21, chr10q11) its overhang matches a paralogous annotated
//! exon exactly, and with the source copy missing from the candidates a pairing turned a multi-mapped
//! read into a unique MAPQ 60 false junction (H7b `chr1:145293376-145295566`, truth NBPF26).

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_denovo::DE_NOVO_INTRON_PENALTY;
use crate::aligner_rescue::{
    CoreContext, OverhangHit, base_matches_dual, eval_denovo_left_hit, eval_denovo_right_hit,
};
use crate::aligner_verify::MateAlignment;
use crate::seq::PackedRead2Bit;
use crate::splice_motif::{classify_acceptor_dinuc, classify_donor_dinuc, pair_strand};
use crate::splicing::SpliceStrand;

/// Shortest overhang paired with a far annotated site (the de novo anchor rule beyond 2.5 kb).
const MIN_PAIR_OVERHANG: usize = 12;
/// How far an exon core may run past the annotated site it ends at (the GTF rescue window).
const SITE_SLACK: usize = 12;
/// Introns shorter than this are the de novo scan's job.
const MIN_PAIR_INTRON: u32 = 42;

type Site = (u32, u32, SpliceStrand);

fn is_site(table: &[Site], pos: u32) -> bool {
    table.binary_search_by_key(&pos, |s| s.0).is_ok()
}

/// Distinct site positions of `table` in `[lo, hi]`.
fn site_positions(table: &[Site], lo: u32, hi: u32) -> impl Iterator<Item = u32> + '_ {
    let i = table.partition_point(|s| s.0 < lo);
    let j = table.partition_point(|s| s.0 <= hi).max(i);
    let mut last = None;
    table[i..j]
        .iter()
        .filter_map(move |s| (last.replace(s.0) != Some(s.0)).then_some(s.0))
}

/// Overhang below which a pairing must be exact. A pairing tests up to hundreds of partner sites
/// (a de novo hit needs one exact 10-mer), so a 12-15 bp overhang with a mismatch is too likely to
/// fit some site by chance (~300 x 37 / 4^12 = 7e-4 per read; exact: 2e-5).
const MIN_INEXACT_OVERHANG: usize = 16;

fn keep_specific(best: &mut Option<(i32, OverhangHit)>, cand: Option<(i32, OverhangHit)>) {
    if let Some((q, h)) = cand
        && (h.edits == 0 || h.r_outer.abs_diff(h.r_inner) >= MIN_INEXACT_OVERHANG)
        && best.is_none_or(|(bq, _)| q > bq)
    {
        *best = cand;
    }
}

/// Right overhang at an annotated donor: try every annotated acceptor downstream.
pub(crate) fn try_paired_right_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, OverhangHit)>,
) {
    if !ctx.pair_sites {
        return;
    }
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    // The GTF rescue window: microhomology lets the core run past the annotated donor.
    let b_lo = core_r.saturating_sub(SITE_SLACK).max(core_l + min_a);
    let b_hi = (core_r + 4).min(m.saturating_sub(MIN_PAIR_OVERHANG));
    for b in b_lo..=b_hi {
        let Ok(d) = u32::try_from(ctx.diag + i64::try_from(b).unwrap_or(0)) else {
            continue;
        };
        if !is_site(&ctx.chr.annotated_donors, d) {
            continue;
        }
        let (lo, hi) = (
            d.saturating_add(MIN_PAIR_INTRON),
            d.saturating_add(ctx.cfg.max_intron_len),
        );
        for a in site_positions(&ctx.chr.annotated_acceptors, lo, hi) {
            let (du, au) = (d as usize, a as usize);
            let masks = (
                classify_donor_dinuc(ctx.chr, du),
                classify_acceptor_dinuc(ctx.chr, au),
            );
            if let Some(strand) = pair_strand(masks.0, masks.1, false) {
                let mut one = None;
                eval_denovo_right_hit(ctx, (b, du, au), strand, &mut one);
                keep_specific(best, one);
            }
        }
    }
}

/// Left overhang at an annotated acceptor: try every annotated donor upstream.
pub(crate) fn try_paired_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, OverhangHit)>,
) {
    if !ctx.pair_sites {
        return;
    }
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_l.saturating_sub(4).max(MIN_PAIR_OVERHANG);
    let b_hi = (core_l + SITE_SLACK).min(core_r.saturating_sub(min_a));
    for b in b_lo..=b_hi {
        let Ok(a) = u32::try_from(ctx.diag + i64::try_from(b).unwrap_or(0)) else {
            continue;
        };
        if !is_site(&ctx.chr.annotated_acceptors, a) || a < MIN_PAIR_INTRON {
            continue;
        }
        let (lo, hi) = (
            a.saturating_sub(ctx.cfg.max_intron_len),
            a - MIN_PAIR_INTRON,
        );
        for d in site_positions(&ctx.chr.annotated_donors, lo, hi) {
            let (du, au) = (d as usize, a as usize);
            let masks = (
                classify_donor_dinuc(ctx.chr, du),
                classify_acceptor_dinuc(ctx.chr, au),
            );
            if let Some(strand) = pair_strand(masks.0, masks.1, false) {
                let mut one = None;
                eval_denovo_left_hit(ctx, (b, du, au), strand, &mut one);
                keep_specific(best, one);
            }
        }
    }
}

/// Charge an insertion that sits within its own length of a junction and whose bases continue the
/// exon into the intron onto a canonical motif (donor `+k` or acceptor `-k`): an alternative 5'/3'
/// splice site that a transcript-space alignment wrote as "annotated junction + insertion". It costs
/// a de novo junction extra, so the shifted junction (no indel) wins and the split search re-opens.
/// A deletion is priced the same way only from [`MIN_SHIFT_DELETION`] bp: a short germline deletion
/// ending at a donor reads exactly like an inward site shift (HG002: +337 recurrent H7b false
/// junctions when all deletions were priced, nearly all of them 1-5 bp shifts), while a long one
/// next to a junction is the outward-intron alternative site (H13b RPS19 A3SS +10: `1M10D`).
/// Neither is priced when the indel adds or removes one copy of a k-mer that the reference repeats
/// in tandem there (`tandem_unit`): a site shift reproduces such a read only if the exon happens
/// to be k-periodic at the site (4^-k), while repeat-unit gain/loss is the commonest germline and
/// PCR-slippage indel (H7b HG002 `chr2:189486890` `+TTTCT` in `(TTTTC)n` across a donor).
pub(crate) fn price_shift(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    m: &mut MateAlignment,
) {
    if let Some(chr) = index.chroms.get(usize::from(m.chrom_id))
        && shift_signature(chr, read, m)
    {
        m.edit_distance = m.edit_distance.saturating_add(DE_NOVO_INTRON_PENALTY);
    }
}

/// Shortest junction-adjacent deletion read as a splice-site shift.
const MIN_SHIFT_DELETION: usize = 6;

/// `read` is in alignment orientation (as `try_align_oriented` passes it).
fn shift_signature(chr: &IndexedChrom, read: &PackedRead2Bit, m: &MateAlignment) -> bool {
    let (indels, n_ind) = m.indels_u16();
    let inds = &indels[..n_ind];
    let (mut cur, mut next) = (usize::from(m.r_start), 0);
    n_ind > 0
        && m.spans_slice()
            .iter()
            .zip(m.junctions_slice())
            .any(|(sp, jn)| {
                let first = next;
                cur = span_read_end(inds, &mut next, cur, (sp.end - sp.start) as usize);
                let site = (cur, jn.donor_pos as usize, jn.acceptor_pos as usize);
                inds.iter().enumerate().any(|(i, &(r, d))| {
                    let (r, k) = (usize::from(r), usize::from(d.unsigned_abs()));
                    let pre_junction = (first..next).contains(&i);
                    if d < 0 {
                        // offset before the inserted bases: a left-shifted `xM kI tM` ends `k` later
                        let q = if pre_junction {
                            cur.saturating_sub(k)
                        } else {
                            cur
                        };
                        insertion_shift(chr, read, (q, site.1, site.2), (r, k))
                    } else {
                        k >= MIN_SHIFT_DELETION
                            && deletion_shift(chr, read, site, (r, k), pre_junction)
                    }
                })
            })
}

/// Read offset where a span of `g` reference bases starting at read `cur` ends, walking (and
/// consuming, `*next`) the inline indels `inds[*next..]` inside it (the span covers `end - start`
/// reference bases; `matched_bases` is not used). An insertion at the span end belongs to the next
/// span (`insertion_shift` expects the junction read offset before the inserted bases).
fn span_read_end(inds: &[(u16, i8)], next: &mut usize, mut cur: usize, mut g: usize) -> usize {
    while let Some(&(r, d)) = inds.get(*next) {
        let (r, k) = (usize::from(r), usize::from(d.unsigned_abs()));
        let walked = r.saturating_sub(cur);
        if d > 0 && walked + k <= g {
            (g, cur) = (g - walked - k, r);
        } else if d < 0 && walked < g {
            (g, cur) = (g - walked, r + k);
        } else {
            break;
        }
        *next += 1;
    }
    cur + g
}

/// Insertion of `k` bases at read `r` next to the junction at read `q`: the donor moved `+k` or the
/// acceptor `-k` explains it when the inserted bases match the intron there.
fn insertion_shift(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    (q, don, acc): (usize, usize, usize),
    (r, k): (usize, usize),
) -> bool {
    r.abs_diff(q) <= k
        && ((read_equals_ref(chr, read, q, (don, k))
            && classify_donor_dinuc(chr, don + k) != 0
            && !tandem_unit(chr, don.wrapping_sub(k), k))
            || (acc >= k
                && read_equals_ref(chr, read, q, (acc - k, k))
                && classify_acceptor_dinuc(chr, acc - k) != 0
                && !tandem_unit(chr, acc - k, k)))
}

/// Deletion of `k` bases `t <= 2` read bases after the acceptor (before the donor): the acceptor
/// moved `+k` (the donor `-k`) explains it when those `t` bases also match there. `donor_side`: the
/// deletion lies in the span before the junction (`t = 0` puts both sides at `r == q`).
fn deletion_shift(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    (q, don, acc): (usize, usize, usize),
    (r, k): (usize, usize),
    donor_side: bool,
) -> bool {
    if donor_side {
        r <= q
            && q - r <= 2
            && don >= k + (q - r)
            && read_equals_ref(chr, read, r, (don - k - (q - r), q - r))
            && classify_donor_dinuc(chr, don - k) != 0
            && !tandem_unit(chr, (don - (q - r)).wrapping_sub(2 * k), k)
    } else if r >= q && r - q <= 2 {
        read_equals_ref(chr, read, q, (acc + k, r - q))
            && classify_acceptor_dinuc(chr, acc + k) != 0
            && !tandem_unit(chr, acc + (r - q), k)
    } else {
        false
    }
}

/// The reference repeats `ref[g..g + k]` right after itself: an indel of those `k` bases there is a
/// change in tandem copy number. Insertion: the inserted bases (= the shifted-into intron) also end
/// the exon (`g = site - k`). Deletion: the deleted exon bases are followed (acceptor side) or
/// preceded (donor side) by another copy.
fn tandem_unit(chr: &IndexedChrom, g: usize, k: usize) -> bool {
    let s = &chr.ref_seq;
    g.checked_add(2 * k).is_some_and(|e| e <= s.len())
        && (g..g + k).all(|i| crate::aligner::is_acgt(s[i]) && s[i].eq_ignore_ascii_case(&s[i + k]))
}

/// `rd[q..q + k]` equals the reference (or VCF ALT) at `g..g + k`.
fn read_equals_ref(
    chr: &IndexedChrom,
    rd: &PackedRead2Bit,
    q: usize,
    (g, k): (usize, usize),
) -> bool {
    q + k <= usize::from(rd.len)
        && g + k <= chr.ref_seq.len()
        && (0..k).all(|i| base_matches_dual(chr, rd, q + i, g + i).0)
}
