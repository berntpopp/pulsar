//! De novo overhang scans: find where a read's unaligned end continues, from the genome alone.
//!
//! Near scan: the overhang's first exact 10-mer (8-mer for short left overhangs) is searched in a
//! 16 kb window (2.5 kb for `< 12` bp) past the core, then each hit is tested as a splice partner.
//! A low-quality base inside that k-mer (H13b: `45M30S` for a Q2 base at the overhang start) moves
//! the k-mer up to [`MAX_LQ_SHIFT`] bp into the overhang instead of giving up.
//!
//! Far scan, for introns beyond the near window up to `max_intron_len` (H11: a 34.6 kb exon skip
//! and a 16.9 kb A3SS soft-clipped; STAR reaches them through ~590 kb seed windows around an
//! anchor): one exact 12-mer taken from the overhang next to the core is scanned over the far
//! window, and each hit is tested for every breakpoint of the core boundary. Only canonical motifs
//! qualify, and the overhang must grow with the window: an exact 12-mer plus a `GT-AG` pair falls
//! by chance about `window / 4^12 / 16` times per read (`2e-4` for 64 kb, `2e-3` for 500 kb), so
//! `14` / `16` bp exact (or `+4` bp with one mismatch) bound it to `~1e-5` and `~5e-7`. Repeats
//! are the real risk (an error-laden read end matching an Alu/L1 copy 100 kb away), so the k-mer
//! must be rare in the window, exactly one hit may qualify, and the overhang must disagree with
//! the straight (unspliced) continuation of the core, and with a small indel next to it, like
//! intron sequence does (`>= 1/2` mismatches). The far scan runs only in [`far_rescue`], once per
//! read whose best alignment leaves an end unexplained.

use crate::aligner::VariantSplicedIndex;
use crate::aligner_denovo::{
    BitPattern, build_kmer_pattern, is_informative_kmer, scan_bitplane_pattern,
};
use crate::aligner_exec::AlignConfig;
use crate::aligner_locus::BestMateTracker;
use crate::aligner_rescue::{
    CoreContext, OverhangHit, eval_denovo_left_hit, eval_denovo_right_hit, is_adapter_3p_at,
    is_adapter_5p_at,
};
use crate::aligner_verify::{
    GenomicCand, MateAlignment, compute_genomic_diff_words, count_range_ones, find_xdrop_core,
    verify_genomic,
};
use crate::seq::PackedRead2Bit;
use crate::splice_motif::{
    MIN_NONCANON_ANCHOR, classify_acceptor_dinuc, classify_donor_dinuc, mask_to_strand, pair_strand,
};
use crate::splicing::SpliceStrand;

/// Near-scan window (bp) for overhangs of `>= 12` bp; shorter ones scan [`SHORT_SCAN_BP`].
const DENOVO_SCAN_BP: usize = 16_384;
const SHORT_SCAN_BP: usize = 2_500;
/// Breakpoint search slack (bp) inward from the X-drop exon core end for de novo splice sites.
const DE_NOVO_SITE_SLACK: usize = 6;
/// How far a near-scan k-mer may move into the overhang to skip low-quality bases.
const MAX_LQ_SHIFT: usize = 6;

/// Slack (bp) past the placed mate's outer end that a mate-facing overhang partner may reach.
const MATE_BOUND_SLACK: usize = 1_000;

/// Exact k-mer taken from the overhang, adjacent to the core boundary.
const FAR_K: usize = 12;
/// A k-mer hitting more often than this in the far window is a repeat: the placement is ambiguous.
const FAR_MAX_HITS: usize = 2;
/// Indels (bp) next to the core that explain an overhang locally, before any far junction.
const LOCAL_INDEL: i64 = 4;

/// Overhang (bp, exact) a far junction needs for its intron length; one mismatch costs `+4` bp.
const fn far_min_overhang(intron: usize) -> u16 {
    if intron <= 65_536 { 14 } else { 16 }
}

/// `(min donor, max acceptor)` for the de novo overhang partners of read candidate `gc`, given its
/// placed mate (option A, `overhang_mate_bound`). In an inward `FR` pair the fragment ends at the
/// reverse mate's end and starts at the forward mate's start, so the forward read's right overhang
/// cannot splice past the mate's end and the reverse read's left overhang not before the mate's
/// start (`+ MATE_BOUND_SLACK`). Unbounded without a mate, on another chromosome or the same
/// strand, when the candidate lies past the mate (discordant), and for the side facing away.
pub(crate) fn mate_partner_bound(
    anchor: Option<&MateAlignment>,
    gc: &GenomicCand,
    read_len: u8,
    cfg: &AlignConfig,
) -> (usize, usize) {
    let open = (0, usize::MAX);
    let Some(a) = anchor
        .filter(|a| cfg.overhang_mate_bound && a.chrom_id == gc.chrom_id && a.is_rc != gc.is_rc)
    else {
        return open;
    };
    let (s, e) = (a.start_pos(), a.end_pos());
    // A clipped outer mate end may hide an intron (an unspliced 5' overhang): no bound then.
    let (s_clip, e_clip) = (a.r_start > 0, a.soft_clipped > a.r_start);
    if !gc.is_rc && !e_clip && gc.diag1 <= i64::from(e) {
        (0, e as usize + MATE_BOUND_SLACK)
    } else if gc.is_rc && !s_clip && i64::from(s) <= gc.diag1 + i64::from(read_len) {
        ((s as usize).saturating_sub(MATE_BOUND_SLACK), usize::MAX)
    } else {
        open
    }
}

/// Read range `[lo, hi)` of an overhang hit.
const fn overhang_range(h: &OverhangHit) -> (usize, usize) {
    if h.r_outer > h.r_inner {
        (h.r_inner, h.r_outer)
    } else {
        (h.r_outer, h.r_inner)
    }
}

/// Whether read `[lo, hi)` mismatches the core's own diagonal like intron sequence (`>= 1/2`).
fn unlike_straight(ctx: &CoreContext<'_>, (lo, hi): (usize, usize)) -> bool {
    2 * count_range_ones(&ctx.err_words, lo, hi) >= hi.saturating_sub(lo)
}

/// Whether read `[lo, hi)` also mismatches every diagonal a small indel next to the core would
/// put it on (H13b: a 1-bp deletion near the read start became a 107 kb junction to a repeat).
fn unlike_local_indel(ctx: &CoreContext<'_>, (lo, hi): (usize, usize)) -> bool {
    (-LOCAL_INDEL..=LOCAL_INDEL).all(|s| {
        let (err, _) = compute_genomic_diff_words(ctx.chr, ctx.read, ctx.diag + s);
        2 * count_range_ones(&err, lo, hi) >= hi - lo
    })
}

/// Whether a far candidate's overhang is specific enough for the window it came from.
fn far_ok(ctx: &CoreContext<'_>, h: &OverhangHit) -> bool {
    let intron = h.junc.1.saturating_sub(h.junc.0) as usize;
    let (lo, hi) = overhang_range(h);
    h.edits <= 1
        && hi - lo >= usize::from(far_min_overhang(intron) + 4 * u16::from(h.edits))
        && unlike_local_indel(ctx, (lo, hi))
}

/// Scan the read k-mer at `q` over `range`; `eval(h, slot)` tests one hit. The single qualifying
/// hit goes to `best`; none or several (a repeat) leave it untouched.
fn scan_far(
    ctx: &CoreContext<'_>,
    range: (usize, usize),
    q: usize,
    eval: impl Fn(usize, &mut Option<(i32, OverhangHit)>),
    best: &mut Option<(i32, OverhangHit)>,
) {
    if !is_informative_kmer(ctx.read, q, FAR_K) || !unlike_straight(ctx, (q, q + FAR_K)) {
        return;
    }
    let pat = build_kmer_pattern(ctx.read, q, FAR_K);
    let mut hits = [0usize; FAR_MAX_HITS + 1];
    let n = scan_bitplane_pattern(&ctx.chr.blocks, range, &pat, &mut hits);
    if n > FAR_MAX_HITS {
        return;
    }
    let (mut found, mut n_ok) = (None, 0usize);
    for &h in &hits[..n] {
        let mut one = None;
        eval(h, &mut one);
        if one.is_some_and(|(_, c)| far_ok(ctx, &c)) {
            (found, n_ok) = (one, n_ok + 1);
        }
    }
    if n_ok == 1 && best.is_none() {
        *best = found;
    }
}

fn canonical_pair(ctx: &CoreContext<'_>, du: usize, au: usize) -> Option<SpliceStrand> {
    mask_to_strand(classify_donor_dinuc(ctx.chr, du) & classify_acceptor_dinuc(ctx.chr, au))
}

/// Right overhang (read `b..`) onto a canonical acceptor `near_bp..max_intron_len` downstream.
pub(crate) fn try_far_right_overhang(
    ctx: &CoreContext<'_>,
    (core_l, core_r): (usize, usize),
    best: &mut Option<(i32, OverhangHit)>,
) {
    let near_bp = DENOVO_SCAN_BP;
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let (b_lo, b_hi) = (
        core_r
            .saturating_sub(DE_NOVO_SITE_SLACK)
            .max(core_l + min_a),
        core_r,
    );
    let q = b_hi; // the k-mer lies right of every breakpoint
    if !ctx.far_scan
        || best.is_some()
        || b_lo > b_hi
        || q + FAR_K > m
        || m - b_hi < usize::from(far_min_overhang(0))
        || is_adapter_3p_at(ctx.read, q)
    {
        return;
    }
    let Ok(d_lo) = usize::try_from(ctx.diag + i64::try_from(b_lo).unwrap_or(0)) else {
        return;
    };
    let max_intron = ctx.cfg.max_intron_len as usize;
    // `range` bounds whole k-mers (exclusive end), so the last acceptor sits FAR_K before it.
    let range = (
        d_lo + near_bp,
        (d_lo + (q - b_lo) + max_intron + FAR_K)
            .min(ctx.chr.ref_seq.len())
            .min(ctx.partner_bound.1.saturating_add(q - b_lo + FAR_K)),
    );
    let eval = |h: usize, slot: &mut Option<(i32, OverhangHit)>| {
        for b in b_lo..=b_hi {
            let (du, au) = (d_lo + (b - b_lo), h - (q - b));
            if au > du + near_bp
                && au - du <= max_intron
                && let Some(strand) = canonical_pair(ctx, du, au)
            {
                eval_denovo_right_hit(ctx, (b, du, au), strand, slot);
            }
        }
    };
    scan_far(ctx, range, q, eval, best);
}

/// Left overhang (read `..b`) onto a canonical donor `near_bp..max_intron_len` upstream.
pub(crate) fn try_far_left_overhang(
    ctx: &CoreContext<'_>,
    (core_l, core_r): (usize, usize),
    best: &mut Option<(i32, OverhangHit)>,
) {
    let near_bp = DENOVO_SCAN_BP;
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let (b_lo, b_hi) = (
        core_l,
        (core_l + DE_NOVO_SITE_SLACK).min(core_r.saturating_sub(min_a)),
    );
    let q = b_lo; // the k-mer `q - FAR_K..q` lies left of every breakpoint
    if !ctx.far_scan || best.is_some() || b_lo > b_hi || q < usize::from(far_min_overhang(0)) {
        return;
    }
    let Ok(a_lo) = usize::try_from(ctx.diag + i64::try_from(b_lo).unwrap_or(0)) else {
        return;
    };
    let max_intron = ctx.cfg.max_intron_len as usize;
    let range = (
        a_lo.saturating_sub(max_intron + FAR_K)
            .max(ctx.partner_bound.0.saturating_sub(FAR_K + b_hi - q)),
        a_lo.saturating_sub(near_bp),
    );
    let eval = |h: usize, slot: &mut Option<(i32, OverhangHit)>| {
        for b in b_lo..=b_hi {
            let (du, au) = (h + FAR_K + (b - q), a_lo + (b - b_lo));
            if au > du + near_bp
                && au - du <= max_intron
                && let Some(strand) = canonical_pair(ctx, du, au)
            {
                eval_denovo_left_hit(ctx, (b, du, au), strand, slot);
            }
        }
    };
    scan_far(ctx, range, q - FAR_K, eval, best);
}

/// Offset `off <= MAX_LQ_SHIFT` such that the `k`-mer at `start(off)` is informative (all bases
/// high quality, not low complexity).
fn informative_shift(
    ctx: &CoreContext<'_>,
    k: usize,
    start: impl Fn(usize) -> Option<usize>,
) -> Option<usize> {
    let m = usize::from(ctx.read.len);
    (0..=MAX_LQ_SHIFT)
        .find(|&off| start(off).is_some_and(|p| p + k <= m && is_informative_kmer(ctx.read, p, k)))
}

/// One breakpoint `b` of a near overhang scan: the exact `pat` k-mer at read `k_pos` is searched
/// over genome `range` (k-mer starts, exclusive end); a hit `h` puts the partner site at
/// `h + b - k_pos`. `fixed` is the core-side site (`du` of a right overhang, `au` of a left one).
struct NearProbe {
    right: bool,
    b: usize,
    fixed: usize,
    mask: u8,
    nc_ok: bool,
    k_pos: usize,
    pat: BitPattern,
    range: (usize, usize),
}

impl NearProbe {
    /// No motif at the core-side site: only a non-canonical pair could follow, and only while
    /// nothing better is found (a variant-created `GT` absent from REF, say).
    const fn skip(&self, best_some: bool) -> bool {
        self.mask == 0 && (!self.nc_ok || best_some)
    }

    fn eval(&self, ctx: &CoreContext<'_>, h: usize, best: &mut Option<(i32, OverhangHit)>) {
        let partner = h + self.b - self.k_pos;
        if self.right {
            let other = classify_acceptor_dinuc(ctx.chr, partner);
            if let Some(strand) = pair_strand(self.mask, other, self.nc_ok) {
                eval_denovo_right_hit(ctx, (self.b, self.fixed, partner), strand, best);
            }
        } else if let Some(strand) = pair_strand(
            self.mask,
            classify_donor_dinuc(ctx.chr, partner),
            self.nc_ok,
        ) {
            eval_denovo_left_hit(ctx, (self.b, partner, self.fixed), strand, best);
        }
    }
}

/// Probe of breakpoint `b` of a near right overhang (read `b..`): acceptor `42..16_384` bp
/// downstream of the donor.
fn near_right_probe(ctx: &CoreContext<'_>, b: usize) -> Option<NearProbe> {
    let m = usize::from(ctx.read.len);
    let k = (m - b).min(10);
    let off = informative_shift(ctx, k, |o| Some(b + o))?;
    let du = usize::try_from(ctx.diag + i64::try_from(b).unwrap_or(0)).ok()?;
    if is_adapter_3p_at(ctx.read, b) {
        return None;
    }
    let scan_bp = if m - b < 12 {
        SHORT_SCAN_BP
    } else {
        DENOVO_SCAN_BP
    };
    let s_hi = (du + scan_bp + off + k)
        .min(ctx.chr.ref_seq.len())
        .min(ctx.partner_bound.1.saturating_add(off + k));
    Some(NearProbe {
        right: true,
        b,
        fixed: du,
        mask: classify_donor_dinuc(ctx.chr, du),
        nc_ok: m - b >= MIN_NONCANON_ANCHOR,
        k_pos: b + off,
        pat: build_kmer_pattern(ctx.read, b + off, k),
        range: (du + 42 + off, s_hi),
    })
}

/// Probe of breakpoint `b` of a near left overhang (read `..b`): donor `40..16_384` bp upstream
/// of the acceptor.
fn near_left_probe(ctx: &CoreContext<'_>, b: usize, has_5p: bool) -> Option<NearProbe> {
    let k = if b < 12 || (has_5p && b < 22) { 8 } else { 10 };
    let a_i = ctx.diag + i64::try_from(b).unwrap_or(0);
    let off = informative_shift(ctx, k, |o| b.checked_sub(k + o))?;
    let au = usize::try_from(a_i).ok().filter(|_| a_i >= 2)?;
    let scan_bp = if k == 8 {
        SHORT_SCAN_BP
    } else {
        DENOVO_SCAN_BP
    };
    let s_lo = au
        .saturating_sub(scan_bp + k + off)
        .max(ctx.partner_bound.0.saturating_sub(k + off));
    let s_hi = au.saturating_sub(40 + off).min(ctx.chr.ref_seq.len());
    Some(NearProbe {
        right: false,
        b,
        fixed: au,
        mask: classify_acceptor_dinuc(ctx.chr, au),
        nc_ok: b >= MIN_NONCANON_ANCHOR,
        k_pos: b - k - off,
        pat: build_kmer_pattern(ctx.read, b - k - off, k),
        range: (s_lo, s_hi),
    })
}

/// Scan each breakpoint's k-mer over its window and test every hit, in breakpoint order.
/// When `core_has_edits` and the primary 10-mer finds no hit, retry with a disjoint 2nd 10-mer
/// further into the overhang (`#407` T2: high-error reads).
fn run_near_probes(
    ctx: &CoreContext<'_>,
    probes: &[Option<NearProbe>],
    core_has_edits: bool,
    best: &mut Option<(i32, OverhangHit)>,
) {
    if ctx.cfg.overhang_single_scan {
        single_scan_near(ctx, probes, best);
    } else {
        for p in probes.iter().flatten() {
            if p.skip(best.is_some()) {
                continue;
            }
            let mut hits = [0usize; 64]; // Alu-rich introns: 16 slots filled before the true site
            let n = scan_bitplane_pattern(&ctx.chr.blocks, p.range, &p.pat, &mut hits);
            for &h in &hits[..n] {
                p.eval(ctx, h, best);
            }
        }
    }
    if best.is_none() && core_has_edits {
        fallback_second_10mer(ctx, probes, best);
    }
}

/// Fallback scan with a second disjoint 10-mer past the primary locator when `core_edits > 0`
/// and the primary 10-mer missed due to a sequencing error (`#407` T2).
fn fallback_second_10mer(
    ctx: &CoreContext<'_>,
    probes: &[Option<NearProbe>],
    best: &mut Option<(i32, OverhangHit)>,
) {
    let Some(loc) = primary_locator(probes) else {
        return;
    };
    let k2 = if loc.right {
        let base = loc.k_pos + loc.pat.len;
        informative_shift(ctx, 10, |o| Some(base + o)).map(|o| base + o)
    } else {
        informative_shift(ctx, 10, |o| loc.k_pos.checked_sub(10 + o))
            .and_then(|o| loc.k_pos.checked_sub(10 + o))
    };
    if let Some(k2) = k2 {
        let pat = build_kmer_pattern(ctx.read, k2, 10);
        scan_near_locator(ctx, probes, (k2, &pat), false, best);
    }
}

fn primary_locator(probes: &[Option<NearProbe>]) -> Option<&NearProbe> {
    let all = probes.iter().flatten();
    if probes.iter().flatten().any(|p| p.right) {
        all.max_by_key(|p| p.k_pos)
    } else {
        all.min_by_key(|p| p.k_pos + p.pat.len) // left k-mers differ in length (8 / 10)
    }
}

/// Option D (`overhang_single_scan`): one scan, with the k-mer lying farthest into the overhang
/// (past every breakpoint, so on the partner exon whichever breakpoint is true), over the union of
/// the breakpoints' windows on the overhang diagonal. Each breakpoint then checks its own k-mer
/// only at the hits' diagonals. A hit whose locator k-mer mismatches (read error, SNV) is missed.
fn single_scan_near(
    ctx: &CoreContext<'_>,
    probes: &[Option<NearProbe>],
    best: &mut Option<(i32, OverhangHit)>,
) {
    if let Some(loc) = primary_locator(probes) {
        scan_near_locator(ctx, probes, (loc.k_pos, &loc.pat), true, best);
    }
}

fn scan_near_locator(
    ctx: &CoreContext<'_>,
    probes: &[Option<NearProbe>],
    (loc_k, loc_pat): (usize, &BitPattern),
    verify_probe_kmer: bool,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let lk = loc_pat.len;
    let (lo, hi) = probes
        .iter()
        .flatten()
        .filter(|p| !p.skip(best.is_some()))
        .map(|p| {
            let lo = (p.range.0 + loc_k).saturating_sub(p.k_pos);
            (
                lo,
                (p.range.1 + loc_k + lk).saturating_sub(p.k_pos + p.pat.len),
            )
        })
        .fold((usize::MAX, 0), |(a, b), (l, h)| (a.min(l), b.max(h)));
    if lo >= hi {
        return; // no active breakpoint (or empty windows)
    }
    let mut hits = [0usize; 64];
    let range = (lo, hi.min(ctx.chr.ref_seq.len()));
    let n = scan_bitplane_pattern(&ctx.chr.blocks, range, loc_pat, &mut hits);
    for p in probes.iter().flatten() {
        // Decided once per breakpoint, before its hits, as the per-breakpoint (v0.20) path does.
        if p.skip(best.is_some()) {
            continue;
        }
        let same = !verify_probe_kmer || (p.k_pos == loc_k && p.pat.len == lk);
        for &h in &hits[..n] {
            let Some(hb) = (h + p.k_pos).checked_sub(loc_k) else {
                continue;
            };
            if hb >= p.range.0 && hb + p.pat.len <= p.range.1 && (same || kmer_at(ctx, &p.pat, hb))
            {
                p.eval(ctx, hb, best);
            }
        }
    }
}

/// Whether `pat` matches the genome (REF or ALT per base) exactly at `pos`.
fn kmer_at(ctx: &CoreContext<'_>, pat: &BitPattern, pos: usize) -> bool {
    scan_bitplane_pattern(&ctx.chr.blocks, (pos, pos + pat.len), pat, &mut [0usize; 1]) == 1
}

/// Near right overhang (read `b..`): acceptor partner `42..16_384` bp downstream of the donor.
pub(crate) fn try_near_right_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_r
        .saturating_sub(DE_NOVO_SITE_SLACK)
        .max(core_l + min_a);
    let b_hi = core_r.min(m.saturating_sub(8));
    if b_lo > b_hi || is_adapter_3p_at(ctx.read, core_r) {
        return;
    }
    let probes: [_; DE_NOVO_SITE_SLACK + 1] = core::array::from_fn(|i| {
        (b_lo + i <= b_hi)
            .then(|| near_right_probe(ctx, b_lo + i))
            .flatten()
    });
    let core_has_edits = count_range_ones(&ctx.err_words, core_l, core_r) > 0;
    run_near_probes(ctx, &probes, core_has_edits, best);
}

/// Near left overhang (read `..b`): donor partner `40..16_384` bp upstream of the acceptor.
pub(crate) fn try_near_left_overhang(
    ctx: &CoreContext<'_>,
    core_l: usize,
    core_r: usize,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let b_lo = core_l.max(8);
    let b_hi = (core_l + DE_NOVO_SITE_SLACK).min(core_r.saturating_sub(min_a));
    if b_lo > b_hi || ((9..=11).contains(&core_l) && is_adapter_5p_at(ctx.read, core_l - 9)) {
        return;
    }
    let has_5p = (0..=2).any(|p| is_adapter_5p_at(ctx.read, p));
    let probes: [_; DE_NOVO_SITE_SLACK + 1] = core::array::from_fn(|i| {
        (b_lo + i <= b_hi)
            .then(|| near_left_probe(ctx, b_lo + i, has_5p))
            .flatten()
    });
    let core_has_edits = count_range_ones(&ctx.err_words, core_l, core_r) > 0;
    run_near_probes(ctx, &probes, core_has_edits, best);
}

/// Read bases before a clipped 3' end where the exon core search starts (one syncmer length).
const PIVOT_BACK: usize = 21;

/// Last resort for a read whose best alignment leaves `>= 14` bp at one end unexplained (clipped,
/// or for an unspliced read, past where its exact exon core stops: a junk `56M7I13M` too): re-verify
/// the diagonal of that end's exon with the far scan on. Scanning inside every candidate's rescue
/// cost `~0.5` 500 kb scans per read (2.2x CPU on H7b); after alignment only such reads pay.
/// `pair_sites` is off for a repeat-capped read, as in its main verification.
pub(crate) fn far_rescue(
    index: &VariantSplicedIndex,
    (read, pair_sites): (&PackedRead2Bit, bool),
    tr: &mut BestMateTracker,
    anchor: Option<&MateAlignment>,
    cfg: &AlignConfig,
) {
    let Some(b) = tr.best else { return };
    if let Some((diag, pivot)) = far_side(index, read, &b) {
        let mut gc = GenomicCand {
            pair_sites,
            ..GenomicCand::new(b.chrom_id, b.is_rc, (diag, pivot), (diag, pivot))
        };
        gc.partner_bound = mate_partner_bound(anchor, &gc, read.len, cfg);
        if let Some(c) =
            verify_genomic(index, read, gc, cfg, true).filter(|c| c.junc_cnt > b.junc_cnt)
        {
            tr.observe(c, anchor, cfg);
        }
    }
}

/// `(diagonal, core pivot)` of the exon next to an unexplained read end of `b`, if any: a clip of a
/// spliced read, or where the exact core of the first (last) diagonal of an unspliced one stops.
/// With both ends open, the side whose exon core is longer anchors the scan.
fn far_side(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    b: &MateAlignment,
) -> Option<(i64, u16)> {
    let (m, r_s, r_e) = (
        usize::from(read.len),
        usize::from(b.r_start),
        usize::from(b.r_end),
    );
    let (d_first, d_last) = (
        i64::from(b.start_pos()) - i64::from(b.r_start),
        i64::from(b.end_pos()) - i64::from(b.r_end),
    );
    let p_last = r_e.saturating_sub(PIVOT_BACK);
    // (tail bp, core bp) of the 3' and 5' ends
    let (right, left) = if b.junc_cnt > 0 || (b.edit_distance == 0 && b.soft_clipped == 0) {
        let n = usize::from(b.span_cnt).saturating_sub(1);
        let span_len = |i: usize| usize::from(b.spans[i].matched_bases);
        (
            ((m - r_e, span_len(n)), (d_last, p_last)),
            ((r_s, span_len(0)), (d_first, r_s)),
        )
    } else {
        let chr = index.chroms.get(usize::from(b.chrom_id))?;
        let core = |d: i64, p: usize| {
            let (err, _) = compute_genomic_diff_words(chr, read, d);
            find_xdrop_core(&err, &read.hq_mask, m, p)
        };
        let ((l1, r1), (l2, r2)) = (core(d_first, r_s), core(d_last, p_last));
        (
            ((m - r1, r1 - l1), (d_first, r_s)),
            ((l2, r2 - l2), (d_last, p_last)),
        )
    };
    let need = usize::from(far_min_overhang(0));
    let side = [right, left]
        .into_iter()
        .filter(|((tail, _), _)| *tail >= need)
        .max_by_key(|((_, core), _)| *core)?
        .1;
    Some((side.0, u16::try_from(side.1).ok()?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::realign::RealignTier;
    use crate::splicing::AlignedSpan;

    #[test]
    fn mate_partner_bound_only_bounds_the_mate_facing_side_of_a_concordant_pair() {
        let mate = |is_rc| {
            let (meta, sp) = (
                (0, is_rc, RealignTier::Tier0HammingVcf),
                (5_000, 5_100, 100),
            );
            let span = AlignedSpan::new(sp.0, sp.1, sp.2);
            MateAlignment::single_span(meta, (0, 0, 0, 0), (0, 100), span)
        };
        let (fwd, rev) = (mate(false), mate(true));
        let on = AlignConfig {
            overhang_mate_bound: true,
            ..AlignConfig::default()
        };
        let gc = |chrom, is_rc, diag| GenomicCand::new(chrom, is_rc, (diag, 0), (diag, 0));
        let b = |a: Option<&MateAlignment>, g: GenomicCand, c| mate_partner_bound(a, &g, 100, c);
        let open = (0, usize::MAX);
        // forward read upstream of a reverse mate: acceptor <= mate end + 1 kb
        assert_eq!(b(Some(&rev), gc(0, false, 4_000), &on), (0, 6_100));
        // reverse read downstream of a forward mate: donor >= mate start - 1 kb
        assert_eq!(b(Some(&fwd), gc(0, true, 6_000), &on), (4_000, usize::MAX));
        // switch off, no mate, same strand, other chromosome, discordant placement: unbounded
        let off = AlignConfig {
            overhang_mate_bound: false,
            ..AlignConfig::default()
        };
        assert_eq!(b(Some(&rev), gc(0, false, 4_000), &off), open);
        assert_eq!(b(None, gc(0, false, 4_000), &on), open);
        assert_eq!(b(Some(&fwd), gc(0, false, 4_000), &on), open);
        assert_eq!(b(Some(&rev), gc(1, false, 4_000), &on), open);
        assert_eq!(b(Some(&rev), gc(0, false, 5_101), &on), open);
        assert_eq!(b(Some(&fwd), gc(0, true, 4_899), &on), open);
        // the mate's facing end soft-clipped (maybe an unspliced overhang): unbounded
        let (mut rev_clip, mut fwd_clip) = (rev, fwd);
        (rev_clip.r_end, rev_clip.soft_clipped) = (92, 8);
        (fwd_clip.r_start, fwd_clip.soft_clipped) = (8, 8);
        assert_eq!(b(Some(&rev_clip), gc(0, false, 4_000), &on), open);
        assert_eq!(b(Some(&fwd_clip), gc(0, true, 6_000), &on), open);
        // only the end facing away clipped: still bounded
        (fwd_clip.r_start, fwd_clip.r_end) = (0, 92);
        assert_eq!(
            b(Some(&fwd_clip), gc(0, true, 6_000), &on),
            (4_000, usize::MAX)
        );
    }
}
