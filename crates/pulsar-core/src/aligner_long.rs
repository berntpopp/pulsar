//! Native Long-Read RNA-seq (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) spliced aligner.

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::aligner::{
    IndexedChrom, VIRTUAL_COORD_BASE, VariantSplicedIndex, VirtualTranscriptWindow,
    unpack_virtual_coord,
};
use crate::aligner_exec::{AlignBatchSummary, AlignConfig, FragmentLocus};
use crate::aligner_long_chain::{LongAnchor, chain_locus_anchors};
use crate::aligner_long_cigar::orient_seq;
pub use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S, cigar_to_string, encode_cigar_op,
    format_long_sam_record, populate_long_alignment_cigar, push_cigar_op, quantize_splice_pwm_i8,
};
use crate::index::{ProbeQuery, PulsarHashRecord, probe_query_into};
use crate::phasing::{NativePhasingReport, PhasingConfig, phase_long_alignments};
use crate::seq::{SYNCMER_K, scan_ascii_syncmers_into};
use crate::splice_refine::{refine_long_cohort_splicing, score_splice_motif_pwm};
use crate::splicing::{
    AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand, SpliceTensorConfig,
    SpliceTensorShard, compute_fraser2_jaccard, extract_outrigger_se_mxe, reduce_splice_shards,
};

const MAX_LONG_SEED_OCC: usize = 64;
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
            cigar: Vec::new(),
            spans: Vec::new(),
            junctions: Vec::new(),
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
    let n_threads = rayon::current_num_threads().max(1);
    let chunk_len = reads.len().div_ceil(n_threads * 4).max(1);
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
        .map(|r| align_long_read(index, r.as_ref(), cfg))
        .collect();
    let refine_report = refine_long_cohort_splicing(index, reads, &mut alignments, cfg);
    let mut phasing_report = phase_long_alignments(index, reads, &mut alignments, phase_cfg);
    phasing_report.refine_report = refine_report;
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig {
        min_anchor: cfg.min_splice_anchor,
    });
    let (mut mapped, mut spliced, mut alt_phased) = (0usize, 0usize, 0usize);
    let mut loci = Vec::with_capacity(reads.len());
    for (idx, aln_opt) in alignments.into_iter().enumerate() {
        let Some(aln) = aln_opt else { continue };
        mapped += 1;
        let is_spliced = !aln.junctions.is_empty();
        if is_spliced {
            spliced += 1;
        }
        if aln.haplotype == HaplotypeTag::AltH1 {
            alt_phased += 1;
        }
        shard.observe_raw(aln.chrom_id, aln.haplotype, &aln.spans, &aln.junctions);
        loci.push((
            idx,
            FragmentLocus {
                chrom_id: aln.chrom_id,
                start: aln.start,
                end: aln.end,
                edit_distance: u8::try_from(aln.nm).unwrap_or(u8::MAX),
                is_spliced,
            },
        ));
    }
    let summary = finalize_long_batch(
        reads.len(),
        vec![LongWorkerOut {
            shard,
            mapped,
            spliced,
            alt_phased,
            loci,
        }],
        cfg,
    );
    (summary, phasing_report)
}

struct LongWorkerOut {
    shard: SpliceTensorShard,
    mapped: usize,
    spliced: usize,
    alt_phased: usize,
    loci: Vec<(usize, FragmentLocus)>,
}

fn run_long_chunk<S: AsRef<[u8]>>(
    index: &VariantSplicedIndex,
    chunk: &[S],
    base_idx: usize,
    cfg: &AlignConfig,
) -> LongWorkerOut {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig {
        min_anchor: cfg.min_splice_anchor,
    });
    let (mut mapped, mut spliced, mut alt_phased) = (0usize, 0usize, 0usize);
    let mut loci = Vec::with_capacity(chunk.len());

    for (off, read) in chunk.iter().enumerate() {
        let Some(aln) = align_long_read(index, read.as_ref(), cfg) else {
            continue;
        };
        mapped += 1;
        let is_spliced = !aln.junctions.is_empty();
        if is_spliced {
            spliced += 1;
        }
        if aln.haplotype == HaplotypeTag::AltH1 {
            alt_phased += 1;
        }
        shard.observe_raw(aln.chrom_id, aln.haplotype, &aln.spans, &aln.junctions);
        loci.push((
            base_idx + off,
            FragmentLocus {
                chrom_id: aln.chrom_id,
                start: aln.start,
                end: aln.end,
                edit_distance: u8::try_from(aln.nm).unwrap_or(u8::MAX),
                is_spliced,
            },
        ));
    }
    LongWorkerOut {
        shard,
        mapped,
        spliced,
        alt_phased,
        loci,
    }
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
            if fid < loci.len() {
                loci[fid] = Some(loc);
            }
        }
        shards.push(p.shard);
    }
    let tensor = reduce_splice_shards(&shards);
    let jaccard_rows = compute_fraser2_jaccard(&tensor, cfg.jaccard_pseudocount);
    let outrigger_events = extract_outrigger_se_mxe(&tensor, 5_000);

    AlignBatchSummary {
        total_fragments,
        mapped_fragments,
        spliced_fragments,
        tier0_verifications: mapped_fragments,
        vcf_alt_phased_fragments,
        loci,
        jaccard_rows,
        outrigger_events,
    }
}

/// Align a single arbitrary-length long RNA-seq read against [`VariantSplicedIndex`].
#[must_use]
pub fn align_long_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    if seq.len() < SYNCMER_K || index.chroms.is_empty() {
        return None;
    }
    let mut hits = collect_long_seed_hits(index, seq);
    if hits.len() < 4 && seq.len() <= 2_500 {
        collect_transition_rescued_hits(index, seq, &mut hits);
    }
    if hits.is_empty() {
        return None;
    }

    let loci = top_candidate_loci(&hits);
    let mut rc_cache: Option<Vec<u8>> = None;
    let mut best: Option<LongReadAlignment> = None;
    let mut second_score = 0i32;

    for (chrom_id, is_rc, min_g, max_g) in loci {
        let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
            continue;
        };
        let anchors = extract_locus_anchors(&hits, (chrom_id, is_rc), (min_g, max_g));
        if anchors.is_empty() {
            continue;
        }
        let oriented: &[u8] = if is_rc {
            rc_cache.get_or_insert_with(|| orient_seq(seq, true))
        } else {
            seq
        };
        if let Some((spans, junctions, (q_start, q_end), score)) =
            chain_locus_anchors(chr, oriented, &anchors, cfg)
        {
            let cand = LongReadAlignment {
                chrom_id,
                is_rc,
                start: spans.first().map_or(0, |s| s.start),
                end: spans.last().map_or(0, |s| s.end),
                q_start,
                q_end: q_end.max(q_start),
                mapq: 60,
                chain_score: score,
                dp_score: score,
                haplotype: classify_long_haplotype(chr, oriented, &spans),
                spans,
                junctions,
                ..LongReadAlignment::default()
            };
            update_best_long_cand(&mut best, &mut second_score, cand);
        }
    }
    finalize_best_long_cand(index, seq, &mut rc_cache, &mut best, second_score);
    best
}

fn finalize_best_long_cand(
    index: &VariantSplicedIndex,
    seq: &[u8],
    rc_cache: &mut Option<Vec<u8>>,
    best: &mut Option<LongReadAlignment>,
    second_score: i32,
) {
    if let Some(win) = best {
        win.mapq =
            u8::try_from(((win.chain_score - second_score).max(0) * 2).clamp(1, 60)).unwrap_or(60);
        if let Some(chr) = index.chroms.get(usize::from(win.chrom_id)) {
            let oriented = if win.is_rc {
                rc_cache
                    .get_or_insert_with(|| orient_seq(seq, true))
                    .as_slice()
            } else {
                seq
            };
            populate_long_alignment_cigar(&chr.ref_seq, oriented, win);
        }
    }
}

fn update_best_long_cand(
    best: &mut Option<LongReadAlignment>,
    second_score: &mut i32,
    cand: LongReadAlignment,
) {
    match best {
        None => *best = Some(cand),
        Some(cur) if cand.chain_score > cur.chain_score => {
            *second_score = cur.chain_score;
            *best = Some(cand);
        }
        Some(_) => {
            *second_score = (*second_score).max(cand.chain_score);
        }
    }
}

fn collect_long_seed_hits(index: &VariantSplicedIndex, seq: &[u8]) -> Vec<OrientedSeedHit> {
    let emit_limit = seq.len() - SYNCMER_K + 1;
    let mut raw_sm = Vec::with_capacity((emit_limit >> 2) + 8);
    scan_ascii_syncmers_into(seq, emit_limit, 0, u32::MAX, &mut raw_sm);

    let view = index.hash_index.as_view();
    let mut raw_hits: Vec<PulsarHashRecord> = Vec::with_capacity(MAX_LONG_SEED_OCC + 8);
    let mut out = Vec::with_capacity(raw_sm.len() * 2);
    let max_r = u32::try_from(seq.len() - SYNCMER_K).unwrap_or(0);

    for &(hash, _, k_pos, sm_rc) in &raw_sm {
        raw_hits.clear();
        let q = ProbeQuery::new(hash, 0, true);
        if probe_query_into(view, &q, MAX_LONG_SEED_OCC, &mut raw_hits) > MAX_LONG_SEED_OCC {
            continue;
        }
        for &rec in &raw_hits {
            let is_rc = rec.is_revcomp() != sm_rc;
            let r_pos = if is_rc {
                max_r.saturating_sub(k_pos)
            } else {
                k_pos
            };
            append_record_anchors(index, rec.flat_coord(), is_rc, (r_pos, seq.len()), &mut out);
        }
    }
    out
}

fn collect_transition_rescued_hits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    out: &mut Vec<OrientedSeedHit>,
) {
    let mut mutated = seq.to_vec();
    for pos in (10..seq.len().saturating_sub(10)).step_by(12) {
        mutated[pos] = match mutated[pos] | 0x20 {
            b'a' => b'G',
            b'g' => b'A',
            b'c' => b'T',
            b't' => b'C',
            other => other,
        };
    }
    out.extend(collect_long_seed_hits(index, &mutated));
}

fn append_record_anchors(
    index: &VariantSplicedIndex,
    fc: u32,
    is_rc: bool,
    read_ctx: (u32, usize),
    out: &mut Vec<OrientedSeedHit>,
) {
    let (r_pos, read_len) = read_ctx;
    if fc >= VIRTUAL_COORD_BASE {
        let (win_id, tpl_pos) = unpack_virtual_coord(fc);
        if let Some(win) = index.virtual_windows.get(win_id as usize) {
            project_vwin_anchors(win, tpl_pos, is_rc, (r_pos, read_len), out);
        }
    } else if let Some((chrom_id, g_pos)) = index.resolve_genomic_coord(fc) {
        out.push(OrientedSeedHit {
            chrom_id,
            is_rc,
            anchor: LongAnchor {
                r_pos,
                g_pos,
                is_vwin: false,
            },
        });
    }
}

fn project_vwin_anchors(
    win: &VirtualTranscriptWindow,
    tpl_pos: u16,
    is_rc: bool,
    read_ctx: (u32, usize),
    out: &mut Vec<OrientedSeedHit>,
) {
    let (r_pos, read_len) = read_ctx;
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
                let g_ref = seg.genomic_start + u32::from(t_ref - seg.tpl_offset);
                out.push(OrientedSeedHit {
                    chrom_id: win.chrom_id,
                    is_rc,
                    anchor: LongAnchor {
                        r_pos: r_u32,
                        g_pos: g_ref,
                        is_vwin: true,
                    },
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
        let r_bin = (h.anchor.r_pos >> 3).max(1);
        let b0 = h.anchor.g_pos >> LOCUS_BIN_SHIFT;
        for b in [b0.saturating_sub(1), b0] {
            let entry = bins.entry((h.chrom_id, h.is_rc, b)).or_insert((
                0,
                h.anchor.g_pos,
                h.anchor.g_pos,
                0,
            ));
            entry.1 = entry.1.min(h.anchor.g_pos);
            entry.2 = entry.2.max(h.anchor.g_pos);
            if entry.3 != r_bin {
                entry.0 += if h.anchor.is_vwin { 2 } else { 1 };
                entry.3 = r_bin;
            }
        }
    }
    let mut ranked: Vec<(LocusBinKey, LocusBinVal)> = bins.into_iter().collect();
    ranked.sort_unstable_by_key(|&((cid, is_rc, b), (votes, min_g, _, _))| {
        (core::cmp::Reverse(votes), cid, is_rc, min_g, b)
    });

    let mut out: Vec<(u8, bool, u32, u32)> = Vec::with_capacity(6);
    for ((cid, is_rc, _), (_, min_g, max_g, _)) in ranked {
        let lo = min_g.saturating_sub(250_000);
        let hi = max_g.saturating_add(250_000);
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
    ori: (u8, bool),
    g_bounds: (u32, u32),
) -> Vec<LongAnchor> {
    let (chrom_id, is_rc) = ori;
    let (min_g, max_g) = g_bounds;
    let mut anchors: Vec<LongAnchor> = hits
        .iter()
        .filter(|h| {
            h.chrom_id == chrom_id
                && h.is_rc == is_rc
                && h.anchor.g_pos >= min_g
                && h.anchor.g_pos <= max_g
        })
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
    for i in 0..anchors.len() {
        let cur = anchors[i];
        let diag = i64::from(cur.g_pos) - i64::from(cur.r_pos);
        let is_diag_end = anchors
            .get(i + 1)
            .is_none_or(|nxt| i64::from(nxt.g_pos) - i64::from(nxt.r_pos) != diag);
        if let Some(&prev) = out.last() {
            let prev_diag = i64::from(prev.g_pos) - i64::from(prev.r_pos);
            if diag == prev_diag && cur.r_pos.saturating_sub(prev.r_pos) < 32 && !is_diag_end {
                continue;
            }
        }
        out.push(cur);
    }
    *anchors = out;
}

fn classify_long_haplotype(
    chr: &IndexedChrom,
    oriented_seq: &[u8],
    spans: &[AlignedSpan],
) -> HaplotypeTag {
    if chr.alt_seq.is_empty() {
        return HaplotypeTag::Unknown;
    }
    let mut overlaps_het = false;
    for sp in spans {
        let (s, e) = (sp.start as usize, (sp.end as usize).min(chr.ref_seq.len()));
        if s >= e || chr.ref_seq.get(s..e) == chr.alt_seq.get(s..e) {
            continue;
        }
        overlaps_het = true;
        for p in s..e {
            if chr.ref_seq[p] != chr.alt_seq[p]
                && p >= 5
                && p + 6 <= chr.alt_seq.len()
                && oriented_seq
                    .windows(11)
                    .any(|w| w.eq_ignore_ascii_case(&chr.alt_seq[p - 5..p + 6]))
            {
                return HaplotypeTag::AltH1;
            }
        }
    }
    if overlaps_het {
        HaplotypeTag::RefH2
    } else {
        HaplotypeTag::Unknown
    }
}

pub(crate) fn insert_microexon_into_aln(
    aln: &mut LongReadAlignment,
    i: usize,
    me_pos: u32,
    me_end: u32,
    st: SpliceStrand,
) {
    let m_u16 = u16::try_from(me_end.saturating_sub(me_pos)).unwrap_or(u16::MAX);
    let span_b = aln.spans[i + 1];
    aln.spans.insert(
        i + 1,
        AlignedSpan {
            start: me_pos,
            end: me_end,
            matched_bases: m_u16,
        },
    );
    let old_acc = aln.junctions[i].acceptor_pos;
    aln.junctions[i].acceptor_pos = me_pos;
    aln.junctions[i].right_anchor = m_u16;
    aln.junctions.insert(
        i + 1,
        CandidateJunction {
            donor_pos: me_end,
            acceptor_pos: old_acc,
            strand: st,
            left_anchor: m_u16,
            right_anchor: u16::try_from(span_b.end - span_b.start).unwrap_or(u16::MAX),
        },
    );
}

pub(crate) fn scan_intron_for_microexon(
    ref_seq: &[u8],
    donor_a: u32,
    acceptor_b: u32,
    micro_seq: &[u8],
    strand: SpliceStrand,
) -> Option<u32> {
    let m_len = micro_seq.len();
    let start = (donor_a as usize).saturating_add(20);
    let end = (acceptor_b as usize).saturating_sub(20 + m_len);
    if end <= start || end - start > 50_000 || end + m_len + 2 > ref_seq.len() {
        return None;
    }
    let is_rev = strand == SpliceStrand::Reverse;
    for pos in start..=end {
        let flank_ok = if is_rev {
            ref_seq[pos - 2].eq_ignore_ascii_case(&b'A')
                && ref_seq[pos - 1].eq_ignore_ascii_case(&b'C')
                && ref_seq[pos + m_len].eq_ignore_ascii_case(&b'C')
                && ref_seq[pos + m_len + 1].eq_ignore_ascii_case(&b'T')
        } else {
            ref_seq[pos - 2].eq_ignore_ascii_case(&b'A')
                && ref_seq[pos - 1].eq_ignore_ascii_case(&b'G')
                && ref_seq[pos + m_len].eq_ignore_ascii_case(&b'G')
                && matches!(ref_seq[pos + m_len + 1].to_ascii_uppercase(), b'T' | b'C')
        };
        if !flank_ok {
            continue;
        }
        let mm = ref_seq[pos..pos + m_len]
            .iter()
            .zip(micro_seq.iter())
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .count();
        if mm <= usize::from(m_len >= 9)
            && let Ok(me_pos) = u32::try_from(pos)
            && let Ok(m_u32) = u32::try_from(m_len)
            && score_splice_motif_pwm(ref_seq, donor_a, me_pos, strand) > 0.0
            && score_splice_motif_pwm(ref_seq, me_pos + m_u32, acceptor_b, strand) > 0.0
        {
            return Some(me_pos);
        }
    }
    None
}
