//! Native Long-Read RNA-seq (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) spliced aligner.

use rayon::prelude::*;

use crate::aligner::{
    VIRTUAL_COORD_BASE, VariantSplicedIndex, is_excessive_genomic_repeat, unpack_virtual_coord,
};
use crate::aligner_exec::{AlignBatchSummary, AlignConfig, CalledVariant};
use crate::aligner_long_blind::{
    Picked, annotated_proposal, annotated_ready, blind_loci, blind_proposal, pick_with_blind_check,
};
use crate::aligner_long_cand::{MIN_WG_ALIGNED_QUERY, reseed_partial_candidates};
use crate::aligner_long_chain::{INDEX_SEED_LEN, LongAnchor};
pub use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, cigar_to_string, encode_cigar_op,
    format_long_sam_record, populate_long_alignment_cigar, push_cigar_op, quantize_splice_pwm_i8,
};
use crate::aligner_long_cigar::{orient_seq, poly_tail_bounds};
use crate::aligner_long_junc::{
    drop_unsupported_internal_exons, drop_unsupported_terminal_exons, snap_junctions_to_annotation,
};
use crate::aligner_long_locus::chain_top_loci;
use crate::aligner_long_rescue::rescue_clipped_ends;
use crate::aligner_long_summary::summarize_long_alignments;
use crate::config::PulsarPreset;
use crate::index::{MAX_TAG_REPEAT_COPIES, ProbeQuery, PulsarHashRecord};
use crate::index_dense::{prefetch_dense_offsets, prefetch_dense_run, probe_dense_into};
use crate::phasing::{NativePhasingReport, PhasingConfig, exonic_spans, phase_long_alignments};
use crate::quant_vcf_ase::classify_long_haplotype;
use crate::seq::{SYNCMER_K, scan_ascii_syncmers_into};
use crate::splice_refine::{refine_long_alignments, refine_long_cohort_splicing};
use crate::splicing::{AlignedSpan, CandidateJunction, HaplotypeTag};

const MAX_LONG_SEED_OCC: usize = crate::aligner_verify::MAX_SEED_OCCURRENCES;
const _: () = assert!(MAX_LONG_SEED_OCC < MAX_TAG_REPEAT_COPIES);
/// Anchors kept per candidate locus before same-diagonal thinning; dense `k = 15` seeds put ~1/3
/// anchor per read base on the true locus, and thinning one locus but not a competing one under-scores
/// it, so the cap only bites on reads `> ~5 kb`.
const MAX_LOCUS_ANCHORS: usize = 2048;
/// Min bases of a virtual-window seed on one segment to anchor the read there (chance match 4^-5).
const MIN_VWIN_SEG_OVERLAP: u16 = 5;
/// Bases outside the read's poly(A/T) tail that a seed needs to count as evidence of a locus.
const MIN_NON_TAIL_SEED: usize = 12;
/// Primary seed positions per kb of read below which a read is treated as high-error (~6%
/// divergence: `1000 / 7 * 0.94^21`) and always seeded densely as well.
const MIN_PRIMARY_SEEDS_PER_KB: usize = 40;
/// Weak primary candidate: aligns under this percentage of the non-poly(A/T) read.
const WEAK_ALIGNED_PCT: usize = 80;

/// Full multi-exon spliced alignment for a single long RNA-seq read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LongReadAlignment {
    pub chrom_id: u8,
    pub is_rc: bool,
    pub start: u32,
    pub end: u32,
    pub q_start: u32,
    pub q_end: u32,
    pub mapq: u8,
    /// Number of equally good candidate loci (`NH:i` in SAM; `>= 1`).
    pub num_hits: u8,
    pub chain_score: i32,
    pub dp_score: i32,
    pub nm: u32,
    pub is_secondary: bool,
    pub haplotype: HaplotypeTag,
    pub phase_set: u32,
    pub cigar: Vec<u32>,
    pub spans: Vec<AlignedSpan>,
    pub junctions: Vec<CandidateJunction>,
}

impl Default for LongReadAlignment {
    fn default() -> Self {
        Self {
            chrom_id: 0,
            is_rc: false,
            start: 0,
            end: 0,
            q_start: 0,
            q_end: 0,
            mapq: 60,
            num_hits: 1,
            chain_score: 0,
            dp_score: 0,
            nm: 0,
            is_secondary: false,
            haplotype: HaplotypeTag::Unknown,
            phase_set: 0,
            cigar: Vec::new(),
            spans: Vec::new(),
            junctions: Vec::new(),
        }
    }
}

#[derive(Debug, Copy, Clone)]
pub(crate) struct OrientedSeedHit {
    pub(crate) chrom_id: u8,
    pub(crate) is_rc: bool,
    pub(crate) anchor: LongAnchor,
}

/// Align a batch of arbitrary-length long RNA-seq reads in parallel and compute inline splicing tensors.
#[must_use]
pub fn align_long_batch<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    align_long_batch_with_cigar(index, reads, cfg, false).0
}

/// Align a batch of long RNA-seq reads with configurable base-level `CIGAR` DP emission (`emit_cigar`).
#[must_use]
pub fn align_long_batch_with_cigar<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    cfg: &AlignConfig,
    emit_cigar: bool,
) -> (AlignBatchSummary, Vec<Option<LongReadAlignment>>) {
    let mut alignments: Vec<Option<LongReadAlignment>> = reads
        .par_iter()
        .map(|r| align_long_read_core(index, r.as_ref(), cfg, LongCoreOpts::primary(emit_cigar)))
        .collect();
    // The fusion/circRNA report is not returned, so skip its read-only re-alignment (#360, as #338).
    let _ = refine_long_alignments(index, reads, &mut alignments);
    let summary = summarize_long_alignments(index, &alignments, cfg, PulsarPreset::Hifi);
    (summary, alignments)
}

/// Align a batch of long RNA-seq reads, perform native VCF-free variant discovery, `ADAR` `A-to-I`
/// filtering, read-backed `MEC` haplotype phasing (`PS:i`, `HP:i`), and return both the phased
/// [`AlignBatchSummary`] and [`NativePhasingReport`].
#[must_use]
pub fn align_long_batch_with_phasing<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    cfg: &AlignConfig,
    phase_cfg: &PhasingConfig,
) -> (AlignBatchSummary, NativePhasingReport) {
    let mut alignments: Vec<Option<LongReadAlignment>> = reads
        .par_iter()
        .map(|r| align_long_read_core(index, r.as_ref(), cfg, LongCoreOpts::primary(false)))
        .collect();
    let refine_report = refine_long_cohort_splicing(index, reads, &mut alignments, cfg);
    let mut phasing_report = phase_long_alignments(index, reads, &mut alignments, phase_cfg);
    phasing_report.refine_report = refine_report;
    phasing_report.exonic_spans = exonic_spans(&alignments);
    let mut summary = summarize_long_alignments(index, &alignments, cfg, PulsarPreset::Hifi);
    summary.variant_calls = CalledVariant::from_phasing_report(&phasing_report);
    (summary, phasing_report)
}

/// Align a single arbitrary-length long RNA-seq read against [`VariantSplicedIndex`].
#[must_use]
pub fn align_long_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    align_long_read_core(index, seq, cfg, LongCoreOpts::primary(true))
}

/// Options of [`align_long_read_core`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct LongCoreOpts {
    /// Base-level `CIGAR` DP (else the fast `NM` estimate only).
    pub(crate) emit_cigar: bool,
    /// Arbitrate the locus choice against the annotation-blind re-ranking (#365).
    pub(crate) second_opinion: bool,
}

impl LongCoreOpts {
    /// A primary alignment: with the second opinion.
    pub(crate) const fn primary(emit_cigar: bool) -> Self {
        Self {
            emit_cigar,
            second_opinion: true,
        }
    }
}

pub(crate) fn align_long_read_core(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cfg: &AlignConfig,
    opts: LongCoreOpts,
) -> Option<LongReadAlignment> {
    if seq.len() < SYNCMER_K || index.chroms.is_empty() {
        return None;
    }
    let norm = orient_seq(seq, false);
    let seq = norm.as_ref();
    if is_all_tail(seq) {
        return None;
    }
    let mut hits = collect_long_seed_hits(index, seq, None, seq.len());
    collect_rescued_seed_hits(index, seq, &mut hits);
    drop_poly_tail_hits(&mut hits, 0, seq);
    let dense = index.long_seeds.as_ref();
    let noisy = dense.is_some() && is_high_error_read(&hits, seq);
    let n_pri = hits.len();
    if let Some(d) = dense.filter(|_| noisy) {
        d.collect_hits(index, seq, &mut hits);
        drop_poly_tail_hits(&mut hits, n_pri, seq);
    }
    let mut rc_cache = None;
    // The dense re-seed decisions use the chain-score winner's span (`span`), not a switched one.
    let (mut best, mut second_score, span) =
        best_from_hits(index, seq, (&hits, n_pri, opts), &mut rc_cache, cfg);
    if let Some(d) = dense.filter(|_| !noisy && is_weak_long_cand(span, seq)) {
        d.collect_hits(index, seq, &mut hits);
        drop_poly_tail_hits(&mut hits, n_pri, seq);
        let (b2, s2, span2) = best_from_hits(index, seq, (&hits, n_pri, opts), &mut rc_cache, cfg);
        if accept_dense_cand(span2, span) {
            (best, second_score) = (b2, s2);
        }
    }
    let (mut best, cigar_ready) = best.map_or((None, false), |(a, _, r)| (Some(a), r));
    finalize_best_long_cand(
        index,
        seq,
        &mut rc_cache,
        &mut best,
        (second_score, opts.emit_cigar, cigar_ready),
    );
    best
}

/// Chain the top candidate loci of `hits`, re-seed partial chains locally, and return the best
/// candidate with the runner-up chain score.
fn best_from_hits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    (hits, n_pri, opts): (&[OrientedSeedHit], usize, LongCoreOpts),
    rc_cache: &mut Option<Vec<u8>>,
    cfg: &AlignConfig,
) -> Picked {
    let (mut cands, loci) = chain_top_loci(index, (seq, &mut *rc_cache), hits, cfg);
    if index.is_whole_genome() {
        reseed_partial_candidates(index, seq, &mut cands, cfg);
    }
    let mut alts = Vec::new();
    let blind = opts
        .second_opinion
        .then(|| blind_loci((hits, n_pri), &loci, cfg))
        .flatten();
    if blind.is_some() || (opts.second_opinion && annotated_ready(&cands, cfg)) {
        let rev = rc_cache.get_or_insert_with(|| orient_seq(seq, true).into_owned());
        let oriented = [seq, rev.as_slice()];
        alts.extend(blind.and_then(|b| blind_proposal(index, oriented, b, cfg)));
        alts.extend(annotated_proposal(index, oriented, &cands, cfg));
    }
    let (mut best, second_score, mut span) =
        pick_with_blind_check(index, (seq, rc_cache), cands, alts, (cfg, opts.emit_cigar));
    // A lone ~21-mer hit with no extendable flank is genome-wide noise, not evidence of origin.
    if index.is_whole_genome() {
        best.take_if(|&mut (_, q_len, _)| q_len < MIN_WG_ALIGNED_QUERY);
        span.take_if(|&mut (q0, q1)| q1.saturating_sub(q0) < MIN_WG_ALIGNED_QUERY);
    }
    (best, second_score, span)
}

/// Whether the read is a poly(A/T) tail with fewer than 16 other bases, which [`poly_tail_bounds`]
/// does not clip: it aligned to a genomic poly(A) run with `MAPQ` 60.
fn is_all_tail(seq: &[u8]) -> bool {
    let ta = seq.iter().rev().take_while(|&&b| b == b'A').count();
    let tail = ta.max(seq.iter().take_while(|&&b| b == b'T').count());
    tail >= SYNCMER_K && tail + 16 > seq.len()
}

/// Drop the hits from index `from` on that hold fewer than [`MIN_NON_TAIL_SEED`] bases outside
/// the read's poly(A/T) tail: the tail is clipped, so such a seed placed a read at a genomic poly(A)
/// run without one aligned base (`134S23D26S`).
fn drop_poly_tail_hits(hits: &mut Vec<OrientedSeedHit>, from: usize, seq: &[u8]) {
    let (r0, re) = poly_tail_bounds(seq);
    if (r0, re) == (0, seq.len()) {
        return;
    }
    let mut i = 0usize;
    hits.retain(|h| {
        i += 1;
        let (r, len) = (h.anchor.r_pos as usize, usize::from(h.anchor.len));
        let lo = if h.is_rc {
            seq.len().saturating_sub(r + len)
        } else {
            r
        };
        // A transcript-window anchor starts where its exon does, not where its seed does.
        i <= from
            || h.anchor.is_vwin
            || (lo + len).min(re).saturating_sub(lo.max(r0)) >= MIN_NON_TAIL_SEED
    });
}

/// `true` when the primary 21-mer syncmers hit fewer than [`MIN_PRIMARY_SEEDS_PER_KB`] distinct read
/// positions per kb (outside poly(A/T) tails): ~10%-divergence `ONT` reads, not `HiFi` / `RNA004`.
fn is_high_error_read(hits: &[OrientedSeedHit], seq: &[u8]) -> bool {
    let (r0, re) = poly_tail_bounds(seq);
    let max_r = u32::try_from(seq.len().saturating_sub(SYNCMER_K)).unwrap_or(0);
    let mut pos: Vec<u32> = hits
        .iter()
        .map(|h| [h.anchor.r_pos, max_r.saturating_sub(h.anchor.r_pos)][usize::from(h.is_rc)])
        .collect();
    pos.sort_unstable();
    pos.dedup();
    pos.len() * 1000 < MIN_PRIMARY_SEEDS_PER_KB * re.saturating_sub(r0)
}

/// A low-error read is re-seeded densely when no candidate aligns `>= WEAK_ALIGNED_PCT` of it
/// (`best` = the winner's query span `(q_start, q_end)`).
fn is_weak_long_cand(best: Option<(u32, u32)>, seq: &[u8]) -> bool {
    let Some((q0, q1)) = best else { return true };
    let (r0, re) = poly_tail_bounds(seq);
    (q1.saturating_sub(q0) as usize) * 100 < WEAK_ALIGNED_PCT * re.saturating_sub(r0)
}

/// Keep the dense re-chain only if it aligns at least as much of the read (query spans).
fn accept_dense_cand(dense: Option<(u32, u32)>, prior: Option<(u32, u32)>) -> bool {
    let len = |(q0, q1): (u32, u32)| q1.saturating_sub(q0);
    dense.is_some_and(|d| prior.is_none_or(|p| len(d) >= len(p)))
}

fn finalize_best_long_cand(
    index: &VariantSplicedIndex,
    seq: &[u8],
    rc_cache: &mut Option<Vec<u8>>,
    best: &mut Option<LongReadAlignment>,
    (second_score, emit_cigar, cigar_ready): (i32, bool, bool),
) {
    let Some(win) = best else { return };
    win.mapq =
        u8::try_from(((win.chain_score - second_score).max(0) * 2).clamp(0, 60)).unwrap_or(60);
    win.num_hits = win.num_hits.max(1 + u8::from(win.mapq == 0));
    let Some(chr) = index.chroms.get(usize::from(win.chrom_id)) else {
        return;
    };
    let oriented = if win.is_rc {
        rc_cache.get_or_insert_with(|| orient_seq(seq, true).into_owned())
    } else {
        seq
    };
    if emit_cigar {
        if !cigar_ready {
            populate_long_alignment_cigar(&chr.ref_seq, oriented, win);
        }
        if drop_unsupported_internal_exons(chr, win) {
            populate_long_alignment_cigar(&chr.ref_seq, oriented, win);
        }
        snap_junctions_to_annotation(chr, oriented, win);
        if drop_unsupported_terminal_exons(chr, oriented, win) {
            populate_long_alignment_cigar(&chr.ref_seq, oriented, win);
        }
        rescue_clipped_ends(chr, oriented, win);
    } else {
        populate_long_nm_fast(&chr.ref_seq, oriented, win);
    }
    (win.haplotype, win.phase_set) = classify_long_haplotype(chr, oriented, win);
}

pub(crate) fn populate_long_nm_fast(ref_seq: &[u8], oriented: &[u8], aln: &mut LongReadAlignment) {
    use crate::aligner_long_cigar::find_9mer_in_window;
    let (mut q_cur, mut total_nm) = ((aln.q_start as usize).min(oriented.len()), 0u32);
    for sp in &aln.spans {
        let (gs, ge) = (
            (sp.start as usize).min(ref_seq.len()),
            (sp.end as usize).min(ref_seq.len()),
        );
        let len = ge.saturating_sub(gs);
        let q_win = (q_cur.saturating_sub(16), q_cur + 16);
        q_cur = find_9mer_in_window(ref_seq, oriented, gs, q_win)
            .unwrap_or(q_cur)
            .min(oriented.len());
        let (mut shift, mut matched, mut ins_bp) = (0isize, 0usize, 0usize);
        for off in (0..len).step_by(32) {
            let rt = &ref_seq[gs + off..(gs + off + 32).min(ge)];
            let m0 = eval_block_shift(rt, oriented, q_cur + off, shift, 0).0;
            let (ds, (bsc, bm)) = if m0 + 2 >= rt.len() {
                (0, (m0, m0))
            } else {
                (-8isize..=8)
                    .map(|d| (d, eval_block_shift(rt, oriented, q_cur + off, shift, d)))
                    .max_by_key(|&(d, (sc, m))| (sc, m, -d.abs()))
                    .unwrap_or((0, (m0, m0)))
            };
            if bsc > m0 + 3 {
                (shift, matched) = (shift + ds, matched + bm);
                ins_bp += usize::try_from(ds.max(0)).unwrap_or(0);
            } else {
                matched += m0;
            }
        }
        total_nm += u32::try_from(len.saturating_sub(matched) + ins_bp).unwrap_or(0);
        q_cur = (q_cur + len)
            .saturating_add_signed(shift)
            .min(oriented.len());
    }
    aln.nm = total_nm;
}

fn eval_block_shift(rt: &[u8], seq: &[u8], q0: usize, s0: isize, d: isize) -> (usize, usize) {
    use crate::aligner_long_cigar::count_exact;
    let sl = |sh| {
        q0.checked_add_signed(sh)
            .and_then(|qp| seq.get(qp..qp + rt.len()))
    };
    let Some(qs1) = sl(s0 + d) else {
        return (0, 0);
    };
    let m_full = count_exact(rt, qs1);
    let Some(qs0) = sl(s0).filter(|_| d != 0) else {
        return (m_full, m_full);
    };
    let del = usize::try_from((-d).max(0)).unwrap_or(0).min(rt.len());
    let (mut best, mut m) = ((m_full, m_full), count_exact(&rt[del..], &qs1[del..]));
    for s in 0..rt.len().saturating_sub(del + 4) {
        m = m + usize::from(rt[s].eq_ignore_ascii_case(&qs0[s]))
            - usize::from(rt[s + del].eq_ignore_ascii_case(&qs1[s + del]));
        best = best.max((m + del, m));
    }
    best
}

fn collect_long_seed_hits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    orig_pos: Option<&[u32]>,
    orig_len: usize,
) -> Vec<OrientedSeedHit> {
    let view = index.hash_index.as_view();
    let n_b = view.num_buckets();
    if seq.len() < SYNCMER_K || n_b == 0 {
        return Vec::new();
    }
    let emit_limit = seq.len() - SYNCMER_K + 1;
    let mut raw_sm = Vec::with_capacity((emit_limit >> 2) + 8);
    scan_ascii_syncmers_into(seq, emit_limit, 0, u32::MAX, &mut raw_sm);
    let bkt = |h| ProbeQuery::new(h, 0).bucket_index(n_b);
    let pf = |i: usize, f: fn(crate::index_dense::DenseHashIndexView<'_>, usize)| {
        if let Some(&(h, ..)) = raw_sm.get(i) {
            f(view, bkt(h));
        }
    };
    (0..16).for_each(|j| pf(j, prefetch_dense_offsets));
    (0..8).for_each(|j| pf(j, prefetch_dense_run));
    let mut raw_hits: Vec<PulsarHashRecord> = Vec::with_capacity(MAX_TAG_REPEAT_COPIES + 8);
    let mut out = Vec::with_capacity(raw_sm.len() * 2);
    let max_r = u32::try_from(orig_len.saturating_sub(SYNCMER_K)).unwrap_or(0);
    for (i, &(hash, _, k_pos, sm_rc)) in raw_sm.iter().enumerate() {
        pf(i + 16, prefetch_dense_offsets);
        pf(i + 8, prefetch_dense_run);
        raw_hits.clear();
        let q = ProbeQuery::new(hash, 0);
        let _ = probe_dense_into(view, &q, MAX_TAG_REPEAT_COPIES, &mut raw_hits);
        if index.is_whole_genome() && is_excessive_genomic_repeat(&raw_hits, MAX_LONG_SEED_OCC) {
            continue;
        }
        let orig_r = orig_pos
            .and_then(|m| m.get(k_pos as usize).copied())
            .unwrap_or(k_pos);
        for &rec in &raw_hits {
            let is_rc = rec.is_revcomp() != sm_rc;
            let r_pos = [orig_r, max_r.saturating_sub(orig_r)][usize::from(is_rc)];
            append_record_anchors(index, rec.flat_coord(), is_rc, (r_pos, orig_len), &mut out);
        }
    }
    out
}

fn needs_seed_rescue(hits: &[OrientedSeedHit], seq: &[u8]) -> bool {
    if seq.len() > 3_500 {
        return false;
    }
    let (r0, re) = poly_tail_bounds(seq);
    let max_r = u32::try_from(seq.len().saturating_sub(SYNCMER_K)).unwrap_or(0);
    let (mut mask, mut has_5p, mut has_3p) = (0u64, false, false);
    for h in hits {
        let r_fwd = [h.anchor.r_pos, max_r.saturating_sub(h.anchor.r_pos)][usize::from(h.is_rc)];
        let r = r_fwd as usize;
        mask |= 1u64 << ((r_fwd >> 5) & 63);
        has_5p |= r < r0 + 220;
        has_3p |= r + 220 >= re;
    }
    mask.count_ones() < 4 || !has_5p || !has_3p
}

fn collect_rescued_seed_hits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    out: &mut Vec<OrientedSeedHit>,
) {
    let targeted_ref = !index.is_whole_genome();
    let should_rescue = if targeted_ref {
        needs_seed_rescue(out, seq)
    } else {
        out.len() < 4 && seq.len() <= 2_500
    };
    if !should_rescue {
        return;
    }
    if targeted_ref {
        for expand in [true, false] {
            let (mut mut_seq, mut orig_pos) = (Vec::new(), Vec::new());
            let mut i = 0usize;
            while i < seq.len() {
                let b = seq[i];
                let mut run = 1usize;
                while i + run < seq.len() && seq[i + run].eq_ignore_ascii_case(&b) {
                    run += 1;
                }
                let inc = usize::from(expand && (3..=6).contains(&run));
                let dec = usize::from(!expand && (4..=8).contains(&run));
                let emit = run + inc - dec;
                let base_i = u32::try_from(i).unwrap_or(0);
                for k in 0..emit {
                    mut_seq.push(b);
                    orig_pos.push(base_i + u32::try_from(k.min(run - 1)).unwrap_or(0));
                }
                i += run;
            }
            let n = seq.len();
            out.extend(collect_long_seed_hits(index, &mut_seq, Some(&orig_pos), n));
        }
    }
    let mut mutated = seq.to_vec();
    for pos in (10..seq.len().saturating_sub(10)).step_by(22) {
        mutated[pos] = match mutated[pos] | 0x20 {
            b'a' => b'G',
            b'g' => b'A',
            b'c' => b'T',
            b't' => b'C',
            other => other,
        };
    }
    out.extend(collect_long_seed_hits(index, &mutated, None, seq.len()));
}

pub(crate) fn append_record_anchors(
    index: &VariantSplicedIndex,
    fc: u32,
    is_rc: bool,
    (r_pos, read_len): (u32, usize),
    out: &mut Vec<OrientedSeedHit>,
) {
    let push = |out: &mut Vec<OrientedSeedHit>, chrom_id, r_pos, g_pos, is_vwin| {
        let anchor = LongAnchor {
            r_pos,
            g_pos,
            is_vwin,
            len: INDEX_SEED_LEN,
        };
        out.push(OrientedSeedHit {
            chrom_id,
            is_rc,
            anchor,
        });
    };
    if fc < VIRTUAL_COORD_BASE {
        if let Some((chrom_id, g_pos)) = index.resolve_genomic_coord(fc) {
            push(out, chrom_id, r_pos, g_pos, false);
        }
        return;
    }
    let (win_id, tpl_pos) = unpack_virtual_coord(fc);
    let Some(win) = index.virtual_windows.get(win_id as usize) else {
        return;
    };
    let k_u16 = u16::try_from(SYNCMER_K).unwrap_or(21);
    for seg in &win.segments {
        let seg_end = seg.tpl_offset.saturating_add(seg.len);
        let overlap = seg_end
            .min(tpl_pos.saturating_add(k_u16))
            .saturating_sub(tpl_pos.max(seg.tpl_offset));
        // A seed spanning a window junction anchors only the segments holding >= 5 of its bases: a
        // 1-2 bp spill onto the next exon matches by chance, and as a seed anchor it chained an
        // intronic pseudoexon read onto another transcript's acceptor.
        if overlap >= MIN_VWIN_SEG_OVERLAP {
            let t_ref = tpl_pos.clamp(seg.tpl_offset, seg_end.saturating_sub(1));
            let r_ref = i64::from(r_pos) + i64::from(t_ref) - i64::from(tpl_pos);
            if let Ok(r_usize) = usize::try_from(r_ref)
                && r_usize < read_len
                && let Ok(r_u32) = u32::try_from(r_usize)
            {
                let g_pos = seg.genomic_start + u32::from(t_ref - seg.tpl_offset);
                push(out, win.chrom_id, r_u32, g_pos, true);
            }
        }
    }
}

/// Sort, merge duplicate `(r_pos, g_pos)` anchors (keeping `is_vwin`), and thin dense diagonals.
pub(crate) fn tidy_locus_anchors(anchors: &mut Vec<LongAnchor>) {
    anchors.sort_unstable();
    anchors.dedup_by(|a, b| {
        let dup = a.r_pos == b.r_pos && a.g_pos == b.g_pos;
        b.is_vwin |= dup && a.is_vwin;
        dup
    });
    thin_collinear_anchors(anchors);
}

fn thin_collinear_anchors(anchors: &mut Vec<LongAnchor>) {
    if anchors.len() <= MAX_LOCUS_ANCHORS {
        return;
    }
    let mut out: Vec<LongAnchor> = Vec::with_capacity(anchors.len().min(MAX_LOCUS_ANCHORS));
    let diag_of = |a: LongAnchor| i64::from(a.g_pos) - i64::from(a.r_pos);
    for i in 0..anchors.len() {
        let (cur, diag) = (anchors[i], diag_of(anchors[i]));
        let is_end = anchors.get(i + 1).is_none_or(|&n| diag_of(n) != diag);
        let skip = out.last().is_some_and(|&p| {
            diag_of(p) == diag && cur.r_pos.saturating_sub(p.r_pos) < 32 && !is_end
        });
        if !skip {
            out.push(cur);
        }
    }
    *anchors = out;
}

#[cfg(test)]
mod tests {
    use super::{
        LongAnchor, OrientedSeedHit, drop_poly_tail_hits, needs_seed_rescue, tidy_locus_anchors,
    };
    #[test]
    fn dedup_locus_anchors_merges_is_vwin_flag() {
        let h = |is_vwin| LongAnchor {
            r_pos: 10,
            g_pos: 100,
            is_vwin,
            len: 21,
        };
        let mut out = vec![h(false), h(true)];
        tidy_locus_anchors(&mut out);
        assert_eq!((out.len(), out[0].is_vwin), (1, true));
    }

    #[test]
    fn needs_seed_rescue_uses_forward_coords_for_rc_poly_a_reads() {
        // 1000-bp read with a 250-bp 3' poly(A) tail -> forward non-tail bounds are (0, 750).
        let mut seq = vec![b'C'; 750];
        seq.extend_from_slice(&[b'A'; 250]);
        let max_r = u32::try_from(seq.len() - crate::seq::SYNCMER_K).unwrap_or(0);
        let rc_hit = |fwd_r: u32| OrientedSeedHit {
            chrom_id: 0,
            is_rc: true,
            anchor: LongAnchor {
                r_pos: max_r - fwd_r,
                g_pos: 1000 + fwd_r,
                is_vwin: false,
                len: 21,
            },
        };
        // RC hits spanning both forward ends (50, 250, 450, 650) need no rescue.
        let full: Vec<_> = [50, 250, 450, 650].into_iter().map(rc_hit).collect();
        assert!(!needs_seed_rescue(&full, &seq));
        // RC hits missing the forward 5' end (all >= 300) MUST trigger rescue.
        let miss_5p: Vec<_> = [300, 400, 500, 650].into_iter().map(rc_hit).collect();
        assert!(needs_seed_rescue(&miss_5p, &seq));
    }

    /// Seeds that lie (almost) wholly in the clipped poly(A) tail are no evidence of a locus.
    #[test]
    fn poly_tail_seeds_are_dropped_on_both_strands() {
        // 100-bp read, poly(A) at 70..100; the RC strand sees it at 0..30.
        let seq = [vec![b'C'; 70], vec![b'A'; 30]].concat();
        let hit = |is_rc, r_pos| OrientedSeedHit {
            chrom_id: 0,
            is_rc,
            anchor: LongAnchor {
                r_pos,
                g_pos: 1_000,
                is_vwin: false,
                len: 21,
            },
        };
        let mut hits = [
            (false, 58),
            (false, 59),
            (false, 75),
            (true, 21),
            (true, 20),
            (true, 3),
        ]
        .map(|(rc, r)| hit(rc, r))
        .to_vec();
        drop_poly_tail_hits(&mut hits, 0, &seq);
        let kept: Vec<_> = hits.iter().map(|h| (h.is_rc, h.anchor.r_pos)).collect();
        assert_eq!(kept, [(false, 58), (true, 21)]);
    }
}
