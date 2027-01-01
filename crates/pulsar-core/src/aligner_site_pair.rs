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
    CoreContext, OverhangHit, eval_denovo_left_hit, eval_denovo_right_hit,
};
use crate::aligner_verify::{MateAlignment, diff_dual_chunk};
use crate::seq::PackedRead2Bit;
use crate::splice_motif::{classify_acceptor_dinuc, classify_donor_dinuc, pair_strand};
use crate::splicing::SpliceStrand;

/// Shortest overhang paired with a far annotated site (the de novo anchor rule beyond 2.5 kb).
pub(crate) const MIN_PAIR_OVERHANG: usize = 12;
/// How far an exon core may run past the annotated site it ends at (the GTF rescue window).
pub(crate) const SITE_SLACK: usize = 12;
/// Introns shorter than this are the de novo scan's job.
const MIN_PAIR_INTRON: u32 = 42;

pub(crate) type Site = (u32, u32, SpliceStrand);

/// Distinct site positions of `table` in `[lo, hi]`.
pub(crate) fn site_positions(table: &[Site], lo: u32, hi: u32) -> impl Iterator<Item = u32> + '_ {
    let i = table.partition_point(|s| s.0 < lo);
    let mut last = None;
    table[i..]
        .iter()
        .take_while(move |s| s.0 <= hi)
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

/// Read bases next to a junction, for a word-parallel check of a partner site before it is evaluated.
struct SiteProbe {
    lo: u64,
    hi: u64,
    n: u64,
    len: usize,
    /// The 8 bases next to the junction.
    near: u64,
    /// Maximum edits `denovo_overhang_penalty` can accept for this overhang's remaining length.
    max_ed: u32,
}

impl SiteProbe {
    /// Up to 16 bases after (`right`) or before read offset `b`; an overhang has at least 8.
    fn new(read: &PackedRead2Bit, b: usize, right: bool) -> Option<Self> {
        let rem = if right {
            usize::from(read.len).saturating_sub(b)
        } else {
            b
        };
        let len = rem.min(16);
        let start = if right { b } else { b - len };
        let plane = |p| PackedRead2Bit::slice_plane(p, start, len);
        (len >= 8).then(|| Self {
            lo: plane(&read.seq_lo),
            hi: plane(&read.seq_hi),
            n: plane(&read.n_mask),
            len,
            near: if right { 0xFF } else { 0xFF << (len - 8) },
            max_ed: match rem {
                40.. => 4,
                30.. => 3,
                20.. => 2,
                _ => 1,
            },
        })
    }

    /// `false` only if no overhang starting here can be kept: that takes 8 exact bases next to the
    /// junction, or [`MIN_INEXACT_OVERHANG`] bases with at most `max_ed` edits ([`keep_specific`]).
    fn may_fit(&self, chr: &IndexedChrom, start: usize) -> bool {
        if start + self.len > chr.ref_seq.len() {
            return true;
        }
        let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(start);
        let ref_diff = (rl ^ self.lo) | (rh ^ self.hi);
        let alt_diff = (al ^ self.lo) | (ah ^ self.hi);
        let err = ((ref_diff & alt_diff) | self.n) & ((1 << self.len) - 1);
        err & self.near == 0
            || (self.len >= MIN_INEXACT_OVERHANG && err.count_ones() <= self.max_ed)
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
    if b_lo > b_hi {
        return;
    }
    let d_lo_i = ctx.diag + i64::try_from(b_lo).unwrap_or(0);
    let d_hi_i = ctx.diag + i64::try_from(b_hi).unwrap_or(0);
    if d_hi_i < 0 {
        return;
    }
    let Ok(d_lo) = u32::try_from(d_lo_i.max(0)) else {
        return;
    };
    let d_hi = u32::try_from(d_hi_i).unwrap_or(u32::MAX);
    for d in site_positions(&ctx.chr.annotated_donors, d_lo, d_hi) {
        let Ok(b) = usize::try_from(i64::from(d) - ctx.diag) else {
            continue;
        };
        let du = d as usize;
        let d_mask = classify_donor_dinuc(ctx.chr, du);
        let Some(probe) = SiteProbe::new(ctx.read, b, true).filter(|_| d_mask != 0) else {
            continue;
        };
        let (lo, hi) = (
            d.saturating_add(MIN_PAIR_INTRON),
            d.saturating_add(ctx.cfg.max_intron_len),
        );
        for a in site_positions(&ctx.chr.annotated_acceptors, lo, hi) {
            let au = a as usize;
            if !probe.may_fit(ctx.chr, au) {
                continue;
            }
            let a_mask = classify_acceptor_dinuc(ctx.chr, au);
            if let Some(strand) = pair_strand(d_mask, a_mask, false) {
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
    if b_lo > b_hi {
        return;
    }
    let a_lo_i = ctx.diag + i64::try_from(b_lo).unwrap_or(0);
    let a_hi_i = ctx.diag + i64::try_from(b_hi).unwrap_or(0);
    if a_hi_i < i64::from(MIN_PAIR_INTRON) {
        return;
    }
    let Ok(a_lo) = u32::try_from(a_lo_i.max(i64::from(MIN_PAIR_INTRON))) else {
        return;
    };
    let a_hi = u32::try_from(a_hi_i).unwrap_or(u32::MAX);
    for a in site_positions(&ctx.chr.annotated_acceptors, a_lo, a_hi) {
        let Ok(b) = usize::try_from(i64::from(a) - ctx.diag) else {
            continue;
        };
        let au = a as usize;
        let a_mask = classify_acceptor_dinuc(ctx.chr, au);
        let Some(probe) = SiteProbe::new(ctx.read, b, false).filter(|_| a_mask != 0) else {
            continue;
        };
        let (lo, hi) = (
            a.saturating_sub(ctx.cfg.max_intron_len),
            a - MIN_PAIR_INTRON,
        );
        for d in site_positions(&ctx.chr.annotated_donors, lo, hi) {
            let du = d as usize;
            if du >= probe.len && !probe.may_fit(ctx.chr, du - probe.len) {
                continue;
            }
            let d_mask = classify_donor_dinuc(ctx.chr, du);
            if let Some(strand) = pair_strand(d_mask, a_mask, false) {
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
pub(crate) fn span_read_end(
    inds: &[(u16, i8)],
    next: &mut usize,
    mut cur: usize,
    mut g: usize,
) -> usize {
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
///
/// Zeroes `n_mask` before calling `diff_dual_chunk` to preserve strict bit-exactness with the
/// legacy `base_matches_dual` path (which did not check `rd.n_mask`).
pub(crate) fn read_equals_ref(
    chr: &IndexedChrom,
    rd: &PackedRead2Bit,
    q: usize,
    (g, k): (usize, usize),
) -> bool {
    if q + k > usize::from(rd.len) || g + k > chr.ref_seq.len() {
        return false;
    }
    let rd = &PackedRead2Bit {
        n_mask: [0; 3],
        ..*rd
    };
    let mut off = 0;
    while off < k {
        let chunk = (k - off).min(64);
        if diff_dual_chunk(chr, rd, q + off, g + off, chunk).0 != 0 {
            return false;
        }
        off += chunk;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    use crate::aligner_exec::AlignConfig;
    use crate::aligner_verify::compute_genomic_diff_words;

    fn mk_ctx<'a>(
        chr: &'a IndexedChrom,
        read: &'a PackedRead2Bit,
        cfg: &'a AlignConfig,
        diag: i64,
    ) -> CoreContext<'a> {
        let (err_words, alt_words) = compute_genomic_diff_words(chr, read, diag);
        CoreContext {
            chr,
            read,
            cfg,
            chrom_id: 0,
            is_rc: false,
            diag,
            err_words,
            alt_words,
            min_denovo_core: 32,
            far_scan: false,
            pair_sites: true,
            partner_bound: (0, usize::MAX),
            exact_only: false,
        }
    }

    #[test]
    fn paired_overhang_handles_clamping_min_intron_duplicates_and_no_motif() {
        let mut ref_seq: Vec<u8> = (0..600u32)
            .map(|i| b"ACGT"[((i * 7 + (i >> 2)) & 3) as usize])
            .collect();
        ref_seq[198..200].copy_from_slice(b"AA");
        ref_seq[200..202].copy_from_slice(b"GT");
        ref_seq[398..400].copy_from_slice(b"AG");
        let mut idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: ref_seq.clone(),
            }],
            &[],
            &[],
        );
        idx.chroms[0].annotated_donors = vec![
            (198, 300, SpliceStrand::Forward),
            (200, 300, SpliceStrand::Forward),
            (200, 350, SpliceStrand::Forward),
        ];
        idx.chroms[0].annotated_acceptors = vec![
            (MIN_PAIR_INTRON - 1, 0, SpliceStrand::Forward),
            (MIN_PAIR_INTRON, 0, SpliceStrand::Forward),
            (400, 100, SpliceStrand::Forward),
            (400, 150, SpliceStrand::Forward),
        ];
        let (chr, cfg) = (&idx.chroms[0], AlignConfig::default());

        let read_r = PackedRead2Bit::from_ascii(
            &[&ref_seq[160..200], &ref_seq[400..420]].concat(),
            &[b'I'; 60],
        );
        let mut best_r = None;
        try_paired_right_overhang(&mk_ctx(chr, &read_r, &cfg, 160), 0, 40, &mut best_r);
        let hr = best_r.expect("right paired overhang should rescue").1;
        assert_eq!(
            (hr.junc.0, hr.junc.1, hr.r_inner, hr.r_outer),
            (200, 400, 40, 60)
        );

        let read_l = PackedRead2Bit::from_ascii(
            &[&ref_seq[180..200], &ref_seq[400..440]].concat(),
            &[b'I'; 60],
        );
        let mut best_l = None;
        try_paired_left_overhang(&mk_ctx(chr, &read_l, &cfg, 380), 20, 60, &mut best_l);
        let hl = best_l.expect("left paired overhang should rescue").1;
        assert_eq!(
            (hl.junc.0, hl.junc.1, hl.r_inner, hl.r_outer),
            (200, 400, 20, 0)
        );

        let ctx_neg = mk_ctx(chr, &read_l, &cfg, -30);
        let mut best_neg = None;
        try_paired_right_overhang(&ctx_neg, 0, 20, &mut best_neg);
        try_paired_left_overhang(&ctx_neg, 20, 60, &mut best_neg);
        assert!(best_neg.is_none());
    }

    /// The word check may only drop partner sites whose evaluation keeps nothing.
    #[test]
    fn a_partner_site_dropped_by_the_probe_never_holds_an_overhang() {
        use crate::seq::mix64;
        let pick = |i: u64, n: u64| usize::try_from(mix64(i) % n).unwrap();
        let mut seq: Vec<u8> = (0..4_000).map(|i| b"ACGT"[pick(i, 4)]).collect();
        seq[1_000..1_002].copy_from_slice(b"GT");
        seq[2_998..3_000].copy_from_slice(b"AG");
        seq[3_009] = b'N';
        let ctg = [IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        }];
        let idx = VariantSplicedIndex::build(&ctg, &[], &[]);
        let (chr, cfg) = (&idx.chroms[0], AlignConfig::default());
        let (mut dropped, mut kept) = (0, 0);
        for i in 0..20_000u64 {
            let b = 10 + pick(i ^ 1 << 40, 81);
            let mut r = [&seq[1_000 - b..1_000], &seq[3_000..3_100 - b]].concat();
            for e in 0..pick(i ^ 2 << 40, 5) as u64 {
                let near = (b + pick(i ^ (3 + e) << 41, 40)).saturating_sub(20).min(99);
                r[near] = b"ACGTN"[pick(i ^ (9 + e) << 42, 5)];
            }
            let read = PackedRead2Bit::from_ascii(&r, &[b'I'; 100]);
            for right in [true, false] {
                let diag = i64::try_from(if right { 1_000 - b } else { 3_000 - b }).unwrap();
                let ctx = mk_ctx(chr, &read, &cfg, diag);
                let (mut one, mut best) = (None, None);
                let site = (b, 1_000, 3_000);
                if right {
                    eval_denovo_right_hit(&ctx, site, SpliceStrand::Forward, &mut one);
                } else {
                    eval_denovo_left_hit(&ctx, site, SpliceStrand::Forward, &mut one);
                }
                keep_specific(&mut best, one);
                let start = |p: &SiteProbe| if right { 3_000 } else { 1_000 - p.len };
                let fits =
                    SiteProbe::new(&read, b, right).is_some_and(|p| p.may_fit(chr, start(&p)));
                assert!(fits || best.is_none(), "read {i} b {b} right {right}");
                dropped += usize::from(!fits);
                kept += usize::from(best.is_some());
            }
        }
        assert!(
            dropped > 1_000 && kept > 1_000,
            "{dropped} dropped, {kept} kept"
        );
    }
}
