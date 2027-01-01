// loc-allow: candidate selection and verification with its oracle tests
//! Zero-allocation dual-allele bitplane X-drop, virtual-window, and genomic candidate verification.

use crate::aligner::{IndexedChrom, VariantSplicedIndex, VirtualTranscriptWindow, is_acgt};
use crate::aligner_denovo::{
    discover_local_indel_diag, try_banded_single_indel_gapped, try_bridged_indel_softclip,
};
use crate::aligner_exec::AlignConfig;
use crate::aligner_locus::same_locus;
pub(crate) use crate::aligner_mate::valid_bitmask;
pub use crate::aligner_mate::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use crate::aligner_mate::{boundary_diff_word, overlaps_n_run};
use crate::aligner_rescue::{CoreContext, build_core_or_spliced_candidate};
use crate::aligner_site_pair::SITE_SLACK;
use crate::aligner_virtual::same_window_bases;
use crate::realign::RealignTier;
use crate::seq::{PackedRead2Bit, SYNCMER_K};
use crate::splicing::AlignedSpan;

pub(crate) use crate::aligner_exec::MAX_SEED_OCCURRENCES;
const XDROP_CUTOFF: i32 = 12;

#[derive(Debug, Copy, Clone)]
pub(crate) struct GenomicCand {
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) diag1: i64,
    pub(crate) anchor1: u16,
    pub(crate) diag2: i64,
    pub(crate) anchor2: u16,
    /// Seeds were complete enough to pair far annotated sites (`aligner_site_pair`).
    pub(crate) pair_sites: bool,
    /// `(min donor, max acceptor)` for de novo overhang partners (`mate_partner_bound`).
    pub(crate) partner_bound: (usize, usize),
    /// The read already has an exact, unclipped placement: only another one matters, and no indel
    /// and no de novo junction can be one (each costs at least an edit).
    pub(crate) exact_only: bool,
}

impl GenomicCand {
    #[inline]
    pub(crate) const fn empty(is_rc: bool) -> Self {
        Self::new(0, is_rc, (0, 0), (0, 0))
    }

    #[inline]
    pub(crate) const fn new(chrom_id: u8, is_rc: bool, d1: (i64, u16), d2: (i64, u16)) -> Self {
        Self {
            chrom_id,
            is_rc,
            diag1: d1.0,
            anchor1: d1.1,
            diag2: d2.0,
            anchor2: d2.1,
            pair_sites: true,
            partner_bound: (0, usize::MAX),
            exact_only: false,
        }
    }
}

#[inline]
pub(crate) fn cmp_mate_quality(a: &MateAlignment, b: &MateAlignment) -> core::cmp::Ordering {
    a.edit_distance
        .cmp(&b.edit_distance)
        .then_with(|| a.soft_clipped.cmp(&b.soft_clipped))
        .then_with(|| (b.junc_cnt > 0).cmp(&(a.junc_cnt > 0)))
        .then_with(|| (b.alt_matches & 0x7F).cmp(&(a.alt_matches & 0x7F)))
        .then_with(|| a.sub_edits().cmp(&b.sub_edits()))
}

#[inline]
pub(crate) fn update_best_mate(best: &mut Option<MateAlignment>, mut cand: MateAlignment) {
    cand.nh = cand.nh.max(1);
    let Some(cur) = best else {
        *best = Some(cand);
        return;
    };
    let cmp = cmp_mate_quality(&cand, cur);
    if cmp.is_lt() {
        *best = Some(cand);
    } else if cmp.is_eq() && !same_locus(&cand, cur) {
        cur.nh = cur.nh.max(1).saturating_add(cand.nh);
    }
}

#[inline]
pub(crate) fn score_with_softclip(
    read: &PackedRead2Bit,
    r_start: usize,
    r_end: usize,
    core_edits: u8,
) -> (u8, u8) {
    let m = usize::from(read.len);
    let clip_total = r_start + m.saturating_sub(r_end);
    if clip_total == 0 {
        return (core_edits, 0);
    }
    let clip_hq =
        count_range_ones(&read.hq_mask, 0, r_start) + count_range_ones(&read.hq_mask, r_end, m);
    let pen = 1 + (clip_hq >> 2);
    let pen_u8 = u8::try_from(pen).unwrap_or(u8::MAX);
    let clip_u8 = u8::try_from(clip_total).unwrap_or(u8::MAX);
    (core_edits.saturating_add(pen_u8), clip_u8)
}

#[inline]
pub(crate) fn count_range_ones(words: &[u64; 3], start: usize, end: usize) -> usize {
    if end <= start {
        return 0;
    }
    let mut sum = 0usize;
    for (w, &word) in words.iter().enumerate() {
        let ws = w * 64;
        let lo = start.max(ws);
        let hi = end.min(ws + 64);
        if lo < hi {
            let mask = valid_bitmask(hi - lo) << (lo - ws);
            sum += (word & mask).count_ones() as usize;
        }
    }
    sum
}

#[inline]
pub(crate) const fn bit_at(words: &[u64; 3], pos: usize) -> bool {
    ((words[pos >> 6] >> (pos & 63)) & 1) != 0
}

pub(crate) fn find_xdrop_core(
    err_words: &[u64; 3],
    hq_mask: &[u64; 3],
    len: usize,
    anchor_r: usize,
) -> (usize, usize) {
    if len == 0 {
        return (0, 0);
    }
    let scan_end = (anchor_r + SYNCMER_K).min(len);
    let pivot = (anchor_r..scan_end)
        .find(|&i| !bit_at(err_words, i))
        .unwrap_or_else(|| anchor_r.min(len - 1));
    (
        xdrop_left(err_words, hq_mask, pivot),
        xdrop_right(err_words, hq_mask, pivot, len),
    )
}

/// End of the best-scoring run `from..r`; steps from error to error, matches score `+1` each.
fn xdrop_right(err_words: &[u64; 3], hq_mask: &[u64; 3], from: usize, len: usize) -> usize {
    let (mut score, mut peak, mut r, mut pos) = (0i32, 0i32, from, from);
    loop {
        let e = next_one(err_words, pos, len);
        add_matches(&mut score, &mut peak, e - pos, || r = e);
        if e == len {
            return r;
        }
        score -= error_cost(hq_mask, e);
        if peak - score >= XDROP_CUTOFF {
            return r;
        }
        pos = e + 1;
    }
}

/// Start of the best-scoring run `l..end`; mirror of [`xdrop_right`].
fn xdrop_left(err_words: &[u64; 3], hq_mask: &[u64; 3], end: usize) -> usize {
    let (mut score, mut peak, mut l, mut pos) = (0i32, 0i32, end, end);
    loop {
        let e = prev_one(err_words, pos);
        let first = e.map_or(0, |e| e + 1);
        add_matches(&mut score, &mut peak, pos - first, || l = first);
        let Some(e) = e else {
            return l;
        };
        score -= error_cost(hq_mask, e);
        if peak - score >= XDROP_CUTOFF {
            return l;
        }
        pos = e;
    }
}

/// Add a run of `n` matches; `on_peak` fires if it reaches the peak score again (ties extend).
#[inline]
fn add_matches(score: &mut i32, peak: &mut i32, n: usize, on_peak: impl FnOnce()) {
    *score += i32::try_from(n).unwrap_or(0);
    if n > 0 && *score >= *peak {
        *peak = *score;
        on_peak();
    }
}

#[inline]
const fn error_cost(hq_mask: &[u64; 3], pos: usize) -> i32 {
    if bit_at(hq_mask, pos) { 3 } else { 2 }
}

/// First set bit in `from..end`, or `end`.
#[inline]
fn next_one(words: &[u64; 3], from: usize, end: usize) -> usize {
    let mut pos = from;
    while pos < end {
        let w = words[pos >> 6] >> (pos & 63);
        if w != 0 {
            return (pos + w.trailing_zeros() as usize).min(end);
        }
        pos = (pos | 63) + 1;
    }
    end
}

/// Last set bit below `end`.
#[inline]
fn prev_one(words: &[u64; 3], end: usize) -> Option<usize> {
    let mut pos = end;
    while pos > 0 {
        let ws = (pos - 1) & !63;
        let w = words[ws >> 6] & valid_bitmask(pos - ws);
        if w != 0 {
            return Some(ws + w.ilog2() as usize);
        }
        pos = ws;
    }
    None
}

pub(crate) fn verify_genomic_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: GenomicCand,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    verify_genomic(index, read, cand, cfg, false)
}

/// [`verify_genomic_candidate`] with the far-intron overhang scan enabled.
pub(crate) fn verify_genomic(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cand: GenomicCand,
    cfg: &AlignConfig,
    far_scan: bool,
) -> Option<MateAlignment> {
    let (chrom_id, diag, anchor_r, is_rc) = (cand.chrom_id, cand.diag1, cand.anchor1, cand.is_rc);
    let chr = index.chroms.get(usize::from(chrom_id))?;
    let m = usize::from(read.len);
    let chr_len = chr.ref_seq.len();
    let (err_words, alt_words) = compute_genomic_diff_words(chr, read, diag);
    let total_errs = count_range_ones(&err_words, 0, m);
    let in_bounds = usize::try_from(diag).is_ok_and(|du| du + m <= chr_len);

    if in_bounds && is_fast_tier0_hit(&err_words, total_errs, m, cfg.fast_subs_for_len(read.len)) {
        let ed = u8::try_from(total_errs).unwrap_or(0);
        let alts = u8::try_from(count_range_ones(&alt_words, 0, m)).unwrap_or(0);
        #[expect(
            clippy::cast_sign_loss,
            clippy::cast_possible_truncation,
            reason = "in_bounds <= 4Gbp"
        )]
        let g_pos = diag as u32;
        let len_u16 = u16::from(read.len);
        return Some(MateAlignment::single_span(
            (chrom_id, is_rc, RealignTier::Tier0HammingVcf),
            (ed, ed, alts, 0),
            (0, len_u16),
            AlignedSpan::new(g_pos, g_pos + u32::from(len_u16), len_u16),
        ));
    }

    let core = find_xdrop_core(&err_words, &read.hq_mask, m, usize::from(anchor_r));
    let ctx = CoreContext {
        chr,
        read,
        cfg,
        chrom_id,
        is_rc,
        diag,
        err_words,
        alt_words,
        min_denovo_core: 32,
        far_scan,
        pair_sites: cand.pair_sites,
        partner_bound: cand.partner_bound,
        exact_only: cand.exact_only,
    };
    if cand.exact_only
        && count_range_ones(
            &err_words,
            core.0 + SITE_SLACK,
            core.1.saturating_sub(SITE_SLACK),
        ) > 0
    {
        return None; // an overhang moves the core ends by at most `SITE_SLACK`
    }
    let mut best = build_core_or_spliced_candidate(&ctx, core);
    if cand.exact_only {
        return best;
    }
    try_bridged_indels(&ctx, cand, core, &mut best);
    try_full_genomic_gapped(&ctx, (total_errs, in_bounds), core, &mut best);
    best
}

fn try_bridged_indels(
    ctx: &CoreContext<'_>,
    cand: GenomicCand,
    core: (usize, usize),
    best: &mut Option<MateAlignment>,
) {
    if !best
        .as_ref()
        .is_some_and(|b| b.junc_cnt > 0 && b.soft_clipped == 0)
    {
        if cand.diag2 != cand.diag1 {
            let is_right = cand.anchor2 > cand.anchor1;
            try_bridged_indel_softclip(ctx, (cand.diag2, cand.anchor2, is_right), core, best);
        }
        if best.as_ref().is_none_or(|b| b.indel_delta == 0)
            && (core.0 >= 11 || usize::from(ctx.read.len).saturating_sub(core.1) >= 10)
            && let Some(alt) = discover_local_indel_diag(ctx.chr, ctx.read, ctx.diag, core)
        {
            try_bridged_indel_softclip(ctx, alt, core, best);
        }
    }
}

#[inline]
pub(crate) fn is_fast_tier0_hit(
    err_words: &[u64; 3],
    total_errs: usize,
    m: usize,
    max_subs: u8,
) -> bool {
    total_errs == 0
        || (total_errs <= usize::from(max_subs)
            && m >= 24
            && count_range_ones(err_words, 0, 12) == 0
            && count_range_ones(err_words, m - 12, m) == 0)
}

fn try_full_genomic_gapped(
    ctx: &CoreContext<'_>,
    info: (usize, bool),
    core: (usize, usize),
    best: &mut Option<MateAlignment>,
) {
    let (total_errs, in_bounds) = info;
    let (m, len_u16) = (usize::from(ctx.read.len), u16::from(ctx.read.len));
    if in_bounds
        && best.as_ref().is_none_or(|b| b.indel_delta == 0)
        && total_errs <= usize::from(ctx.cfg.max_edits_for_len(ctx.read.len))
        && let Ok(g_pos) = u32::try_from(ctx.diag)
    {
        let ed = u8::try_from(total_errs).unwrap_or(u8::MAX);
        let alts = u8::try_from(count_range_ones(&ctx.alt_words, 0, m)).unwrap_or(0);
        let meta = (ctx.chrom_id, ctx.is_rc, RealignTier::Tier0HammingVcf);
        let span = AlignedSpan::new(g_pos, g_pos + u32::from(len_u16), len_u16);
        update_best_mate(
            best,
            MateAlignment::single_span(meta, (ed, ed, alts, 0), (0, u16::from(ctx.read.len)), span),
        );
    }
    if total_errs > 0
        && !best.as_ref().is_some_and(|b| {
            (b.junc_cnt > 0 && b.soft_clipped == 0)
                || (b.indel_delta != 0 && b.soft_clipped == 0 && b.sub_edits() == 0)
        })
    {
        try_banded_single_indel_gapped(ctx, core, best);
    }
}

/// Running state for word-parallel overhang X-drop extension (`aligner_rescue`).
pub(crate) struct DualExtState(i32, i32, usize, u8, u8, u8, u8);

impl DualExtState {
    #[inline]
    pub(crate) const fn new(r0: usize) -> Self {
        Self(0, 0, r0, 0, 0, 0, 0)
    }

    #[inline]
    pub(crate) fn add_matches(
        &mut self,
        hq: u64,
        alt: u64,
        (lo, hi): (usize, usize),
        end_r: usize,
    ) {
        if hi <= lo {
            return;
        }
        let mask = valid_bitmask(hi - lo) << lo;
        self.0 += i32::try_from((hq & mask).count_ones()).unwrap_or(0);
        self.5 = self
            .5
            .saturating_add(u8::try_from((alt & mask).count_ones()).unwrap_or(u8::MAX));
        if self.0 >= self.1 {
            (self.1, self.2, self.4, self.6) = (self.0, end_r, self.3, self.5);
        }
    }

    #[inline]
    pub(crate) fn add_error(&mut self, is_hq: bool, xdrop: i32) -> bool {
        self.0 -= if is_hq { 3 } else { 2 };
        self.3 = self.3.saturating_add(1);
        self.1 - self.0 >= xdrop
    }

    #[inline]
    pub(crate) const fn finish(self) -> (usize, u8, u8) {
        (self.2, self.4, self.6)
    }
}

/// Word-parallel REF/ALT diff for `len <= 64` bases starting at read `rp` and genome `gp`.
///
/// Loads the REF/ALT bitplanes once per word and enters the N-scan only when `[gp, gp + len)`
/// overlaps an `n_run`. Within that path, masks `!is_acgt(ref_seq[b])` so `ALT2 = A` bases at
/// `1/2` sites next to an N run are not misclassified as N.
#[inline]
pub(crate) fn diff_dual_chunk(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
    len: usize,
) -> (u64, u64) {
    if len == 0 {
        return (0, 0);
    }
    let valid_mask = valid_bitmask(len);
    let ql = PackedRead2Bit::slice_plane(&read.seq_lo, rp, len);
    let qh = PackedRead2Bit::slice_plane(&read.seq_hi, rp, len);
    let qn = PackedRead2Bit::slice_plane(&read.n_mask, rp, len);
    let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(gp);
    let mut r_ok = valid_mask;
    if overlaps_n_run(&chr.n_runs, gp, gp + len) {
        for (b, &base) in chr.ref_seq[gp..gp + len].iter().enumerate() {
            if !is_acgt(base) {
                r_ok &= !(1u64 << b);
            }
        }
    }
    let valid_both = (!qn) & r_ok & valid_mask;
    let ref_diff = (rl ^ ql) | (rh ^ qh);
    let alt_diff = (al ^ ql) | (ah ^ qh);
    (
        ((ref_diff & alt_diff) | !valid_both) & valid_mask,
        (ref_diff & !alt_diff) & valid_both,
    )
}

pub(crate) fn compute_genomic_diff_words(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    diag: i64,
) -> ([u64; 3], [u64; 3]) {
    let (m, chr_len) = (usize::from(read.len), chr.ref_seq.len());
    let (mut err_words, mut alt_words) = ([0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let base_i = w * 64;
        let valid = m.saturating_sub(base_i).min(64);
        if valid == 0 {
            break;
        }
        let valid_mask = valid_bitmask(valid);
        let g_w = diag + i64::try_from(base_i).unwrap_or(0);
        if let Ok(gu) = usize::try_from(g_w)
            && gu + valid <= chr_len
        {
            let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(gu);
            let mut r_ok = valid_mask;
            if overlaps_n_run(&chr.n_runs, gu, gu + valid) {
                for (b, &base) in chr.ref_seq[gu..gu + valid].iter().enumerate() {
                    if !is_acgt(base) {
                        r_ok &= !(1u64 << b);
                    }
                }
            }
            let valid_both = (!read.n_mask[w]) & r_ok & valid_mask;
            let ref_diff = (rl ^ read.seq_lo[w]) | (rh ^ read.seq_hi[w]);
            let alt_diff = (al ^ read.seq_lo[w]) | (ah ^ read.seq_hi[w]);
            err_words[w] = ((ref_diff & alt_diff) | !valid_both) & valid_mask;
            alt_words[w] = (ref_diff & !alt_diff) & valid_both;
        } else {
            (err_words[w], alt_words[w]) = boundary_diff_word(read, w, valid, g_w, |gu| {
                chr.ref_seq
                    .get(gu)
                    .filter(|&&rb| is_acgt(rb))
                    .map(|_| chr.blocks.extract_u64_planes(gu))
            });
        }
    }
    (err_words, alt_words)
}

#[inline]
pub(crate) fn is_redundant_exon_diag(best: Option<&MateAlignment>, gc: &GenomicCand) -> bool {
    let Some(b) = best else { return false };
    if b.junc_cnt == 0 || b.soft_clipped > 0 || b.edit_distance > 0 || gc.chrom_id != b.chrom_id {
        return false;
    }
    let diag_5p = i64::from(b.start_pos()) - i64::from(b.r_start);
    let diag_3p = i64::from(b.end_pos()) - i64::from(b.r_end);
    (gc.diag1 - diag_5p).abs() <= 2 || (gc.diag1 - diag_3p).abs() <= 2
}

#[inline]
pub(crate) const fn is_strong_genomic_cand(cand: &MateAlignment, votes: u16, read_len: u8) -> bool {
    votes >= 3
        && cand.core_edits <= 1
        && cand.soft_clipped < 8
        && (cand.edit_distance <= 3
            || (cand.r_end - cand.r_start) as usize * 3 >= read_len as usize * 2)
}

type DiagSlot<Id> = (Id, i64, u16, i64, u16, u16, u16);

fn insert_diag_hit<Id: Copy + Eq>(
    slots: &mut [DiagSlot<Id>; 32],
    (n, cur): &mut (usize, usize),
    id: Id,
    diag: i64,
    r_pos: u16,
) {
    if let Some(s) = slots[..*n]
        .iter_mut()
        .find(|s| s.0 == id && (s.1 - diag).abs() <= 15)
    {
        if r_pos > s.5 {
            (s.5, s.6) = (r_pos, s.6.saturating_add(1));
            if diag != s.1 {
                (s.3, s.4) = (diag, r_pos);
            }
        } else if r_pos < s.2 {
            if diag != s.1 && s.3 == s.1 {
                (s.3, s.4) = (s.1, s.2);
            }
            (s.1, s.2, s.6) = (diag, r_pos, s.6.saturating_add(1));
        } else if r_pos != s.2 && r_pos != s.5 {
            s.6 = s.6.saturating_add(1);
            if diag != s.1 && s.3 == s.1 {
                (s.3, s.4) = (diag, r_pos);
            }
        }
        return;
    }
    let idx = (0..32)
        .map(|off| (*cur + off) & 31)
        .min_by_key(|&i| if i < *n { slots[i].6 } else { 0 })
        .unwrap_or(0);
    (*n, *cur) = ((*n + 1).min(32), idx + 1);
    slots[idx] = (id, diag, r_pos, diag, r_pos, r_pos, 1);
}

/// The four best windows by votes. Windows of other isoforms that put the read on the same bases
/// are one candidate, or they would crowd out a second copy of the gene.
pub(crate) fn top_virtual_diagonals(
    v_hits: &[(u32, i32, u16)],
    windows: &[VirtualTranscriptWindow],
    read_len: u8,
) -> ([(u32, i32, i32, u16); 4], usize) {
    let (mut slots, mut state) = ([DiagSlot::<u32>::default(); 32], (0usize, 0usize));
    for &(wid, diag, r_pos) in v_hits {
        insert_diag_hit(&mut slots, &mut state, wid, i64::from(diag), r_pos);
    }
    slots[..state.0].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let mut out = [(0u32, 0i32, 0i32, 0u16); 4];
    let mut n = 0;
    for (i, s) in slots[..state.0].iter().enumerate() {
        if n == out.len() || (i >= out.len() && s.6 < slots[0].6) {
            break;
        }
        let (d1, d2) = (
            i32::try_from(s.1).unwrap_or(0),
            i32::try_from(s.3).unwrap_or(0),
        );
        let known = |o: &(u32, i32, i32, u16)| {
            // both diagonals: after a deletion only the second may cross the next junction
            same_window_bases(windows, read_len, (o.0, i64::from(o.1)), (s.0, s.1))
                && same_window_bases(windows, read_len, (o.0, i64::from(o.2)), (s.0, s.3))
        };
        if !out[..n].iter().any(known) {
            (out[n], n) = ((s.0, d1, d2, s.2), n + 1);
        }
    }
    (out, n)
}

pub(crate) fn top_genomic_diagonals(
    g_hits: &[(u8, u16, u32)],
    is_rc: bool,
) -> ([(GenomicCand, u16); 6], usize) {
    let (mut slots, mut state) = ([DiagSlot::<u8>::default(); 32], (0usize, 0usize));
    for &(cid, r_pos, g_pos) in g_hits {
        let d = i64::from(g_pos) - i64::from(r_pos);
        insert_diag_hit(&mut slots, &mut state, cid, d, r_pos);
    }
    slots[..state.0].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let take = state.0.min(6);
    let mut out = [(GenomicCand::empty(is_rc), 0u16); 6];
    for (dst, s) in out.iter_mut().zip(&slots[..take]) {
        *dst = (GenomicCand::new(s.0, is_rc, (s.1, s.2), (s.3, s.4)), s.6);
    }
    (out, take)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexSnp};

    /// Per-base reference of [`find_xdrop_core`].
    fn xdrop_per_base(err: &[u64; 3], hq: &[u64; 3], len: usize, anchor: usize) -> (usize, usize) {
        let pivot = (anchor..(anchor + SYNCMER_K).min(len))
            .find(|&i| !bit_at(err, i))
            .unwrap_or_else(|| anchor.min(len - 1));
        let walk = |it: &mut dyn Iterator<Item = usize>, end: usize, off: usize| {
            let (mut score, mut peak, mut at) = (0i32, 0i32, end);
            for i in it {
                score += match (bit_at(err, i), bit_at(hq, i)) {
                    (false, _) => 1,
                    (true, false) => -2,
                    (true, true) => -3,
                };
                if score >= peak {
                    (peak, at) = (score, i + off);
                } else if peak - score >= XDROP_CUTOFF {
                    break;
                }
            }
            at
        };
        let r = walk(&mut (pivot..len), pivot, 1);
        (walk(&mut (0..pivot).rev(), pivot, 0), r)
    }

    #[test]
    fn xdrop_core_matches_per_base_reference() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(7);
        for case in 0..200_000 {
            let len = rng.gen_range(1..=192usize);
            let (d_err, d_lq) = (rng.gen_range(1..60), rng.gen_range(1..20));
            let (mut err, mut hq) = ([0u64; 3], [0u64; 3]);
            // Bits past `len` stay random: the core must ignore them.
            for b in 0..192 {
                err[b >> 6] |= u64::from(rng.gen_range(0..d_err) == 0) << (b & 63);
                hq[b >> 6] |= u64::from(rng.gen_range(0..d_lq) != 0) << (b & 63);
            }
            let anchor = rng.gen_range(0..=len);
            assert_eq!(
                find_xdrop_core(&err, &hq, len, anchor),
                xdrop_per_base(&err, &hq, len, anchor),
                "case {case} len={len} anchor={anchor}"
            );
        }
    }

    #[test]
    fn compute_genomic_diff_words_scores_alt2_c_to_a_at_n_run_as_match() {
        let mut seq = vec![b'T'; 128];
        seq[10..15].copy_from_slice(b"NNNNN");
        seq[62..66].copy_from_slice(b"NRYS");
        let alt2_sites = [8u32, 16, 61, 67];
        let mut snps = Vec::new();
        for &pos in &alt2_sites {
            seq[pos as usize] = b'C';
            snps.push(IndexSnp {
                chrom_id: 0,
                pos_0b: pos,
                alt_base: b'G',
            });
            snps.push(IndexSnp {
                chrom_id: 0,
                pos_0b: pos,
                alt_base: b'A',
            });
        }
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr_alt2".into(),
                seq: seq.clone(),
            }],
            &snps,
            &[],
        );
        let chr = &idx.chroms[0];
        let mut read_seq = seq[0..80].to_vec();
        for &pos in &alt2_sites {
            read_seq[pos as usize] = b'A';
        }
        for p in (10..15).chain(62..66) {
            read_seq[p] = b'A';
        }
        let read = PackedRead2Bit::from_ascii(&read_seq, &[b'I'; 80]);
        let (err_words, alt_words) = compute_genomic_diff_words(chr, &read, 0);
        let (chunk0_err, chunk0_alt) = diff_dual_chunk(chr, &read, 0, 0, 64);
        let (chunk1_err, chunk1_alt) = diff_dual_chunk(chr, &read, 64, 64, 16);
        assert_eq!((err_words[0], alt_words[0]), (chunk0_err, chunk0_alt));
        assert_eq!((err_words[1], alt_words[1]), (chunk1_err, chunk1_alt));
        for &pos in &alt2_sites {
            let p = pos as usize;
            assert_eq!((err_words[p >> 6] >> (p & 63)) & 1, 0);
            assert_eq!((alt_words[p >> 6] >> (p & 63)) & 1, 0);
        }
        for p in (10..15).chain(62..66) {
            assert_eq!((err_words[p >> 6] >> (p & 63)) & 1, 1);
        }
    }
}
