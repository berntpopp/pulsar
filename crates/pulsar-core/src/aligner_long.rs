//! Native Long-Read RNA-seq (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) spliced aligner.

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, VIRTUAL_COORD_BASE, VariantSplicedIndex, unpack_virtual_coord};
use crate::aligner_exec::{AlignBatchSummary, AlignConfig, CalledVariant, FragmentLocus};
use crate::aligner_long_chain::{LongAnchor, chain_locus_anchors};
pub use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, cigar_to_string, encode_cigar_op,
    format_long_sam_record, populate_long_alignment_cigar, push_cigar_op, quantize_splice_pwm_i8,
};
use crate::aligner_long_cigar::{orient_seq, rescue_terminal_splices};
use crate::index::{ProbeQuery, PulsarHashRecord, probe_query_into};
use crate::phasing::{NativePhasingReport, PhasingConfig, phase_long_alignments};
use crate::seq::{SYNCMER_K, scan_ascii_syncmers_into};
use crate::splice_refine::{refine_long_cohort_splicing, score_splice_motif_pwm};
use crate::splicing::{
    AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand, SpliceTensorConfig,
    SpliceTensorShard, classify_intron_motif, compute_fraser2_jaccard, extract_outrigger_se_mxe,
    reduce_splice_shards,
};

const MAX_LONG_SEED_OCC: usize = crate::aligner_verify::MAX_SEED_OCCURRENCES;
const _: () = assert!(MAX_LONG_SEED_OCC < crate::index::MAX_TAG_REPEAT_COPIES);
const MAX_LOCUS_ANCHORS: usize = 512;
const LOCUS_BIN_SHIFT: u32 = 14; // 16,384 bp exon-cluster density bin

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
    pub chain_score: i32,
    pub dp_score: i32,
    pub nm: u32,
    pub is_secondary: bool,
    pub haplotype: HaplotypeTag,
    pub cigar: Vec<u32>,
    pub spans: Vec<AlignedSpan>,
    pub junctions: Vec<CandidateJunction>,
}

impl Default for LongReadAlignment {
    fn default() -> Self {
        let (cigar, spans, junctions) = (Vec::new(), Vec::new(), Vec::new());
        Self {
            chrom_id: 0,
            is_rc: false,
            start: 0,
            end: 0,
            q_start: 0,
            q_end: 0,
            mapq: 60,
            chain_score: 0,
            dp_score: 0,
            nm: 0,
            is_secondary: false,
            haplotype: HaplotypeTag::Unknown,
            cigar,
            spans,
            junctions,
        }
    }
}

#[derive(Debug, Copy, Clone)]
struct OrientedSeedHit {
    chrom_id: u8,
    is_rc: bool,
    anchor: LongAnchor,
}

/// Align a batch of arbitrary-length long RNA-seq reads in parallel and compute inline splicing tensors.
#[must_use]
pub fn align_long_batch<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    reads: &[S],
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let chunk_len = (reads
        .len()
        .div_ceil(rayon::current_num_threads().max(1) * 4))
    .max(1);
    let parts: Vec<LongWorkerOut> = reads
        .par_chunks(chunk_len)
        .enumerate()
        .map(|(cid, chunk)| run_long_chunk(index, chunk, cid * chunk_len, cfg))
        .collect();
    finalize_long_batch(reads.len(), parts, cfg)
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
        .map(|r| align_long_read_core(index, r.as_ref(), cfg, false))
        .collect();
    let refine_report = refine_long_cohort_splicing(index, reads, &mut alignments, cfg);
    let mut phasing_report = phase_long_alignments(index, reads, &mut alignments, phase_cfg);
    phasing_report.refine_report = refine_report;
    let mut out = LongWorkerOut::new(cfg.min_splice_anchor, reads.len());
    for (idx, a) in alignments.into_iter().enumerate() {
        if let Some(aln) = a {
            out.record(idx, &aln);
        }
    }
    let mut summary = finalize_long_batch(reads.len(), vec![out], cfg);
    summary.variant_calls = CalledVariant::from_phasing_report(&phasing_report);
    (summary, phasing_report)
}

struct LongWorkerOut {
    shard: SpliceTensorShard,
    mapped: usize,
    spliced: usize,
    alt_phased: usize,
    loci: Vec<(usize, FragmentLocus)>,
}

impl LongWorkerOut {
    fn new(min_anchor: u16, cap: usize) -> Self {
        let shard = SpliceTensorShard::new(SpliceTensorConfig { min_anchor });
        Self {
            shard,
            mapped: 0,
            spliced: 0,
            alt_phased: 0,
            loci: Vec::with_capacity(cap),
        }
    }

    fn record(&mut self, idx: usize, aln: &LongReadAlignment) {
        let is_spliced = !aln.junctions.is_empty();
        (self.mapped, self.spliced) = (self.mapped + 1, self.spliced + usize::from(is_spliced));
        self.alt_phased += usize::from(aln.haplotype == HaplotypeTag::AltH1);
        self.shard
            .observe_raw(aln.chrom_id, aln.haplotype, &aln.spans, &aln.junctions);
        let edit_distance = u8::try_from(aln.nm).unwrap_or(u8::MAX);
        let (chrom_id, start, end) = (aln.chrom_id, aln.start, aln.end);
        self.loci.push((
            idx,
            FragmentLocus {
                chrom_id,
                start,
                end,
                edit_distance,
                is_spliced,
            },
        ));
    }
}

fn run_long_chunk<S: AsRef<[u8]>>(
    idx: &VariantSplicedIndex,
    chunk: &[S],
    base: usize,
    cfg: &AlignConfig,
) -> LongWorkerOut {
    let mut out = LongWorkerOut::new(cfg.min_splice_anchor, chunk.len());
    for (off, r) in chunk.iter().enumerate() {
        if let Some(aln) = align_long_read_core(idx, r.as_ref(), cfg, false) {
            out.record(base + off, &aln);
        }
    }
    out
}

fn finalize_long_batch(
    total_fragments: usize,
    parts: Vec<LongWorkerOut>,
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let mut shards = Vec::with_capacity(parts.len());
    let (mut mapped_fragments, mut spliced_fragments, mut vcf_alt_phased_fragments) = (0, 0, 0);
    let mut loci = vec![None; total_fragments];
    for p in parts {
        mapped_fragments += p.mapped;
        spliced_fragments += p.spliced;
        vcf_alt_phased_fragments += p.alt_phased;
        for (fid, loc) in p.loci {
            if let Some(slot) = loci.get_mut(fid) {
                *slot = Some(loc);
            }
        }
        shards.push(p.shard);
    }
    let tensor = reduce_splice_shards(&shards);
    AlignBatchSummary {
        total_fragments,
        mapped_fragments,
        spliced_fragments,
        tier0_verifications: mapped_fragments,
        vcf_alt_phased_fragments,
        loci,
        jaccard_rows: compute_fraser2_jaccard(&tensor, cfg.jaccard_pseudocount),
        outrigger_events: extract_outrigger_se_mxe(&tensor, 5_000),
        variant_calls: Vec::new(),
    }
}

/// Align a single arbitrary-length long RNA-seq read against [`VariantSplicedIndex`].
#[must_use]
pub fn align_long_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    align_long_read_core(index, seq, cfg, true)
}

fn align_long_read_core(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cfg: &AlignConfig,
    emit_cigar: bool,
) -> Option<LongReadAlignment> {
    if seq.len() < SYNCMER_K || index.chroms.is_empty() {
        return None;
    }
    let norm = seq
        .iter()
        .any(|&b| b == b'U' || b == b'u')
        .then(|| orient_seq(seq, false));
    let seq = norm.as_deref().unwrap_or(seq);
    let mut hits = collect_long_seed_hits(index, seq, None, seq.len());
    collect_rescued_seed_hits(index, seq, &mut hits);
    if hits.is_empty() {
        return None;
    }
    let (mut rc_cache, mut best, mut second_score) = (None, None::<LongReadAlignment>, 0i32);
    for (chrom_id, is_rc, min_g, max_g) in top_candidate_loci(&hits) {
        let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
            continue;
        };
        let anchors = extract_locus_anchors(&hits, (chrom_id, is_rc), (min_g, max_g));
        let oriented = if is_rc {
            rc_cache.get_or_insert_with(|| orient_seq(seq, true))
        } else {
            seq
        };
        if !anchors.is_empty()
            && let Some((spans, junctions, (q_start, q_end), score)) =
                chain_locus_anchors(chr, oriented, &anchors, cfg)
        {
            let mut c = LongReadAlignment::default();
            (c.chrom_id, c.is_rc, c.q_start, c.q_end) =
                (chrom_id, is_rc, q_start, q_end.max(q_start));
            (c.start, c.end) = (
                spans.first().map_or(0, |s| s.start),
                spans.last().map_or(0, |s| s.end),
            );
            (c.chain_score, c.dp_score, c.spans, c.junctions) = (score, score, spans, junctions);
            if !index.is_whole_genome() {
                rescue_terminal_splices(chr, oriented, &mut c);
                c.chain_score += i32::try_from(c.q_end.saturating_sub(c.q_start) >> 4).unwrap_or(0);
            }
            if best.as_ref().is_none_or(|b| c.chain_score > b.chain_score) {
                second_score = best.as_ref().map_or(second_score, |b| b.chain_score);
                best = Some(c);
            } else {
                second_score = second_score.max(c.chain_score);
            }
        }
    }
    finalize_best_long_cand(
        index,
        seq,
        &mut rc_cache,
        &mut best,
        (second_score, emit_cigar),
    );
    best
}

fn finalize_best_long_cand(
    index: &VariantSplicedIndex,
    seq: &[u8],
    rc_cache: &mut Option<Vec<u8>>,
    best: &mut Option<LongReadAlignment>,
    (second_score, emit_cigar): (i32, bool),
) {
    let Some(win) = best else { return };
    win.mapq =
        u8::try_from(((win.chain_score - second_score).max(0) * 2).clamp(1, 60)).unwrap_or(60);
    let Some(chr) = index.chroms.get(usize::from(win.chrom_id)) else {
        return;
    };
    let oriented = if win.is_rc {
        rc_cache.get_or_insert_with(|| orient_seq(seq, true))
    } else {
        seq
    };
    if emit_cigar {
        populate_long_alignment_cigar(&chr.ref_seq, oriented, win);
    } else {
        populate_long_nm_fast(&chr.ref_seq, oriented, win);
    }
    win.haplotype = classify_long_haplotype(chr, oriented, &win.spans);
}

fn populate_long_nm_fast(ref_seq: &[u8], oriented: &[u8], aln: &mut LongReadAlignment) {
    use crate::aligner_long_cigar::{count_exact, find_9mer_in_window, sync_junction_anchors};
    let (mut q_cur, mut total_nm) = ((aln.q_start as usize).min(oriented.len()), 0u32);
    for sp in &mut aln.spans {
        let (gs, ge) = (
            (sp.start as usize).min(ref_seq.len()),
            (sp.end as usize).min(ref_seq.len()),
        );
        let (len, q_win) = (
            ge.saturating_sub(gs),
            (q_cur.saturating_sub(16), q_cur + 16),
        );
        q_cur = find_9mer_in_window(ref_seq, oriented, gs, q_win)
            .unwrap_or(q_cur)
            .min(oriented.len());
        let (mut shift, mut matched, mut ins_bp) = (0isize, 0usize, 0usize);
        for off in (0..len).step_by(32) {
            let rt = &ref_seq[gs + off..(gs + off + 32).min(ge)];
            let cnt = |sh: isize| {
                (q_cur + off)
                    .checked_add_signed(sh)
                    .and_then(|qp| oriented.get(qp..qp + rt.len()))
                    .map_or(0, |qs| count_exact(rt, qs))
            };
            let m0 = cnt(shift);
            let (ds, bm) = if m0 + 2 >= rt.len() {
                (0, m0)
            } else {
                (-8isize..=8)
                    .map(|d| (d, cnt(shift + d)))
                    .max_by_key(|&(_, m)| m)
                    .unwrap_or((0, m0))
            };
            if bm > m0 + 3 {
                (shift, matched) = (shift + ds, matched + bm);
                ins_bp += usize::try_from(ds.max(0)).unwrap_or(0);
            } else {
                matched += m0;
            }
        }
        sp.matched_bases = u16::try_from(matched.min(len)).unwrap_or(u16::MAX);
        total_nm += u32::try_from(len.saturating_sub(matched) + ins_bp).unwrap_or(0);
        q_cur = (q_cur + len)
            .saturating_add_signed(shift)
            .min(oriented.len());
    }
    sync_junction_anchors(&aln.spans, &mut aln.junctions);
    aln.nm = total_nm;
}

fn collect_long_seed_hits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    orig_pos: Option<&[u32]>,
    orig_len: usize,
) -> Vec<OrientedSeedHit> {
    if seq.len() < SYNCMER_K {
        return Vec::new();
    }
    let emit_limit = seq.len() - SYNCMER_K + 1;
    let mut raw_sm = Vec::with_capacity((emit_limit >> 2) + 8);
    scan_ascii_syncmers_into(seq, emit_limit, 0, u32::MAX, &mut raw_sm);
    let view = index.hash_index.as_view();
    let mut raw_hits: Vec<PulsarHashRecord> = Vec::with_capacity(MAX_LONG_SEED_OCC + 8);
    let mut out = Vec::with_capacity(raw_sm.len() * 2);
    let max_r = u32::try_from(orig_len.saturating_sub(SYNCMER_K)).unwrap_or(0);

    for &(hash, _, k_pos, sm_rc) in &raw_sm {
        raw_hits.clear();
        let q = ProbeQuery::new(hash, 0, true);
        if probe_query_into(view, &q, MAX_LONG_SEED_OCC, &mut raw_hits) > MAX_LONG_SEED_OCC {
            continue;
        }
        let orig_r = orig_pos
            .and_then(|m| m.get(k_pos as usize).copied())
            .unwrap_or(k_pos);
        for &rec in &raw_hits {
            let is_rc = rec.is_revcomp() != sm_rc;
            let r_pos = if is_rc {
                max_r.saturating_sub(orig_r)
            } else {
                orig_r
            };
            append_record_anchors(index, rec.flat_coord(), is_rc, (r_pos, orig_len), &mut out);
        }
    }
    out
}

fn needs_seed_rescue(hits: &[OrientedSeedHit], read_len: usize) -> bool {
    if read_len > 3_500 {
        return false;
    }
    let (mut mask, mut has_5p, mut has_3p) = (0u64, false, false);
    for h in hits {
        mask |= 1u64 << ((h.anchor.r_pos >> 5) & 63);
        has_5p |= h.anchor.r_pos < 220;
        has_3p |= (h.anchor.r_pos as usize) + 220 >= read_len;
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
        needs_seed_rescue(out, seq.len())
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
                let emit = if expand && (3..=6).contains(&run) {
                    run + 1
                } else if !expand && (4..=8).contains(&run) {
                    run - 1
                } else {
                    run
                };
                let base_i = u32::try_from(i).unwrap_or(0);
                for k in 0..emit {
                    mut_seq.push(b);
                    orig_pos.push(base_i + u32::try_from(k.min(run - 1)).unwrap_or(0));
                }
                i += run;
            }
            out.extend(collect_long_seed_hits(
                index,
                &mut_seq,
                Some(&orig_pos),
                seq.len(),
            ));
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

fn append_record_anchors(
    index: &VariantSplicedIndex,
    fc: u32,
    is_rc: bool,
    (r_pos, read_len): (u32, usize),
    out: &mut Vec<OrientedSeedHit>,
) {
    if fc < VIRTUAL_COORD_BASE {
        if let Some((chrom_id, g_pos)) = index.resolve_genomic_coord(fc) {
            let anchor = LongAnchor {
                r_pos,
                g_pos,
                is_vwin: false,
            };
            out.push(OrientedSeedHit {
                chrom_id,
                is_rc,
                anchor,
            });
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
        if tpl_pos < seg_end && tpl_pos.saturating_add(k_u16) > seg.tpl_offset {
            let t_ref = tpl_pos.clamp(seg.tpl_offset, seg_end.saturating_sub(1));
            let r_ref = i64::from(r_pos) + i64::from(t_ref) - i64::from(tpl_pos);
            if let Ok(r_usize) = usize::try_from(r_ref)
                && r_usize < read_len
                && let Ok(r_u32) = u32::try_from(r_usize)
            {
                let g_pos = seg.genomic_start + u32::from(t_ref - seg.tpl_offset);
                let anchor = LongAnchor {
                    r_pos: r_u32,
                    g_pos,
                    is_vwin: true,
                };
                out.push(OrientedSeedHit {
                    chrom_id: win.chrom_id,
                    is_rc,
                    anchor,
                });
            }
        }
    }
}

type LocusBinKey = (u8, bool, u32);
type LocusBinVal = (u32, u32, u32, u32);

fn top_candidate_loci(hits: &[OrientedSeedHit]) -> Vec<(u8, bool, u32, u32)> {
    let mut bins: FxHashMap<LocusBinKey, LocusBinVal> = FxHashMap::default();
    for h in hits {
        let (g, r_bin) = (h.anchor.g_pos, (h.anchor.r_pos >> 3).max(1));
        let b0 = g >> LOCUS_BIN_SHIFT;
        for b in [b0.saturating_sub(1), b0] {
            let e = bins.entry((h.chrom_id, h.is_rc, b)).or_insert((0, g, g, 0));
            (e.1, e.2) = (e.1.min(g), e.2.max(g));
            if e.3 != r_bin {
                (e.0, e.3) = (e.0 + if h.anchor.is_vwin { 2 } else { 1 }, r_bin);
            }
        }
    }
    let mut ranked: Vec<(LocusBinKey, LocusBinVal)> = bins.into_iter().collect();
    ranked.sort_unstable_by_key(|&((cid, is_rc, b), (votes, min_g, _, _))| {
        (core::cmp::Reverse(votes), cid, is_rc, min_g, b)
    });
    let mut out: Vec<(u8, bool, u32, u32)> = Vec::with_capacity(6);
    for ((cid, is_rc, _), (_, min_g, max_g, _)) in ranked {
        let (lo, hi) = (min_g.saturating_sub(250_000), max_g.saturating_add(250_000));
        if !out
            .iter()
            .any(|&(c, r, l, h)| c == cid && r == is_rc && min_g >= l && max_g <= h)
        {
            out.push((cid, is_rc, lo, hi));
            if out.len() >= 6 {
                break;
            }
        }
    }
    out
}

fn extract_locus_anchors(
    hits: &[OrientedSeedHit],
    (cid, is_rc): (u8, bool),
    (lo, hi): (u32, u32),
) -> Vec<LongAnchor> {
    let mut anchors: Vec<LongAnchor> = hits
        .iter()
        .filter(|h| h.chrom_id == cid && h.is_rc == is_rc && (lo..=hi).contains(&h.anchor.g_pos))
        .map(|h| h.anchor)
        .collect();
    anchors.sort_unstable();
    anchors.dedup_by(|a, b| a.r_pos == b.r_pos && a.g_pos == b.g_pos);
    thin_collinear_anchors(&mut anchors);
    anchors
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

fn classify_long_haplotype(chr: &IndexedChrom, seq: &[u8], spans: &[AlignedSpan]) -> HaplotypeTag {
    if chr.alt_seq.is_empty() || seq.len() < 11 {
        return HaplotypeTag::Unknown;
    }
    let (mut h1, mut h2) = (0u32, 0u32);
    for sp in spans {
        let (s, e) = (sp.start as usize, (sp.end as usize).min(chr.ref_seq.len()));
        if s >= e || chr.ref_seq.get(s..e) == chr.alt_seq.get(s..e) {
            continue;
        }
        for p in s..e {
            if chr.ref_seq[p] != chr.alt_seq[p] && p >= 5 && p + 6 <= chr.alt_seq.len() {
                let alt_ctx = &chr.alt_seq[p - 5..p + 6];
                let mut ref_ctx = [0u8; 11];
                ref_ctx.copy_from_slice(alt_ctx);
                ref_ctx[5] = chr.ref_seq[p];
                let has = |ctx: &[u8]| seq.windows(11).any(|w| w.eq_ignore_ascii_case(ctx));
                let (alt_m, ref_m) = (has(alt_ctx), has(&ref_ctx));
                if alt_m != ref_m {
                    let is_h1 = alt_m ^ chr.alt_seq[p].is_ascii_lowercase();
                    (h1, h2) = (h1 + u32::from(is_h1), h2 + u32::from(!is_h1));
                }
            }
        }
    }
    match h1.cmp(&h2) {
        core::cmp::Ordering::Greater => HaplotypeTag::AltH1,
        core::cmp::Ordering::Less => HaplotypeTag::RefH2,
        core::cmp::Ordering::Equal => HaplotypeTag::Unknown,
    }
}

pub(crate) fn insert_microexon_into_aln(
    aln: &mut LongReadAlignment,
    idx: usize,
    me_pos: u32,
    me_end: u32,
    st: SpliceStrand,
) {
    let m_len = u16::try_from(me_end.saturating_sub(me_pos)).unwrap_or(u16::MAX);
    let r_anc =
        u16::try_from(aln.spans[idx + 1].end - aln.spans[idx + 1].start).unwrap_or(u16::MAX);
    aln.spans
        .insert(idx + 1, AlignedSpan::new(me_pos, me_end, m_len));
    let old_acc = aln.junctions[idx].acceptor_pos;
    (
        aln.junctions[idx].acceptor_pos,
        aln.junctions[idx].right_anchor,
    ) = (me_pos, m_len);
    aln.junctions.insert(
        idx + 1,
        CandidateJunction::new(me_end, old_acc, m_len, r_anc, st),
    );
}

pub(crate) fn scan_intron_for_microexon(
    ref_seq: &[u8],
    donor_a: u32,
    acceptor_b: u32,
    micro_seq: &[u8],
    strand: SpliceStrand,
) -> Option<u32> {
    let (m_len, start) = (micro_seq.len(), (donor_a as usize) + 20);
    let end = (acceptor_b as usize).saturating_sub(20 + m_len);
    if end <= start || end - start > 50_000 || end + m_len + 2 > ref_seq.len() {
        return None;
    }
    let exp = if strand == SpliceStrand::Reverse {
        SpliceStrand::Reverse
    } else {
        SpliceStrand::Forward
    };
    for pos in start..=end {
        let (st, is_can) = classify_intron_motif(
            ref_seq[pos + m_len],
            ref_seq[pos + m_len + 1],
            ref_seq[pos - 2],
            ref_seq[pos - 1],
        );
        let m_cnt = crate::aligner_long_cigar::count_exact(&ref_seq[pos..pos + m_len], micro_seq);
        if is_can
            && st == exp
            && m_cnt + usize::from(m_len >= 9) >= m_len
            && let (Ok(me_pos), Ok(m_u32)) = (u32::try_from(pos), u32::try_from(m_len))
            && score_splice_motif_pwm(ref_seq, donor_a, me_pos, strand) > 0.0
            && score_splice_motif_pwm(ref_seq, me_pos + m_u32, acceptor_b, strand) > 0.0
        {
            return Some(me_pos);
        }
    }
    None
}
