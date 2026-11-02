//! Multi-threaded RY-binned zero-allocation execution engine for [`VariantSplicedIndex`].

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::{VIRTUAL_COORD_BASE, VariantSplicedIndex, unpack_virtual_coord};
use crate::aligner_denovo::{rescue_denovo_split_read, rescue_mate_near_anchor};
use crate::aligner_rescue::is_adapter_3p_at;
use crate::aligner_verify::{
    GenomicCand, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, update_best_mate,
    verify_genomic_candidate, verify_virtual_candidate,
};
use crate::binning::{BinningConfig, BucketWorkUnit, two_stage_radix_bin};
use crate::index::{ProbeQuery, PulsarHashRecord, probe_query_into};
use crate::realign::RealignTier;
use crate::seq::{
    BucketSortKey, PackedRead2Bit, SYNCMER_K, Syncmer2Bit, extract_2bit_syncmers_into,
    extract_fragment_sort_key,
};
use crate::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, Fraser2JaccardRow, HaplotypeTag,
    OutriggerEventSummary, SpliceStrand, SpliceTensorConfig, SpliceTensorShard,
    compute_fraser2_jaccard, extract_outrigger_se_mxe, reduce_splice_shards,
};

const MAX_SEED_OCCURRENCES: usize = 32;
const DISCORDANT_PAIR_PENALTY: u16 = 12;

/// Runtime alignment parameters for [`align_paired_batch`].
#[derive(Debug, Copy, Clone, Serialize, Deserialize)]
pub struct AlignConfig {
    pub max_subs_tier0: u8,
    pub max_edits: u8,
    pub max_intron_len: u32,
    pub min_splice_anchor: u16,
    pub jaccard_pseudocount: f64,
}

impl AlignConfig {
    /// Length-scaled edit budget (`10` for `<= 119` bp reads; `~9%` for `121..192` bp reads).
    #[inline]
    #[must_use]
    pub const fn max_edits_for_len(&self, read_len: u8) -> u8 {
        let scaled = read_len.div_euclid(11);
        if scaled > self.max_edits {
            scaled
        } else {
            self.max_edits
        }
    }
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            max_subs_tier0: 2,
            max_edits: 10,
            max_intron_len: 500_000,
            min_splice_anchor: 5,
            jaccard_pseudocount: DEFAULT_JACCARD_PSEUDOCOUNT,
        }
    }
}

/// Mapped coordinate summary for a single paired-end fragment (`0`-based half-open `[start, end)`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentLocus {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub edit_distance: u8,
    pub is_spliced: bool,
}

/// Complete batch alignment, genotyping, and inline `FRASER 2.0` / `Outrigger` output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignBatchSummary {
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub tier0_verifications: usize,
    pub vcf_alt_phased_fragments: usize,
    pub loci: Vec<Option<FragmentLocus>>,
    pub jaccard_rows: Vec<Fraser2JaccardRow>,
    pub outrigger_events: OutriggerEventSummary,
}

struct AlignScratch {
    syncmers: Vec<Syncmer2Bit>,
    raw_hits: Vec<PulsarHashRecord>,
    g_hits: Vec<(u8, u16, u32)>,
    v_hits: Vec<(u32, i32, u16)>,
}

impl AlignScratch {
    fn new() -> Self {
        Self {
            syncmers: Vec::with_capacity(64),
            raw_hits: Vec::with_capacity(40),
            g_hits: Vec::with_capacity(64),
            v_hits: Vec::with_capacity(64),
        }
    }
}

#[derive(Default)]
struct BatchCounters {
    mapped: usize,
    spliced: usize,
    tier0_hits: usize,
    alt_phased: usize,
}

struct WorkerResult {
    shard: SpliceTensorShard,
    counts: BatchCounters,
    loci: Vec<(usize, FragmentLocus)>,
}

/// Align a batch of paired-end fragments `(R1, R2)` end-to-end across Rayon threads.
#[must_use]
pub fn align_paired_batch(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let keys: Vec<BucketSortKey> = pairs
        .par_iter()
        .enumerate()
        .map(|(i, (r1, r2))| {
            let fid = u32::try_from(i).unwrap_or(u32::MAX);
            extract_fragment_sort_key(r1, r2, fid)
        })
        .collect();

    let binned = two_stage_radix_bin(&keys, BinningConfig::default());
    let chunk_len = binned
        .work_units
        .len()
        .div_ceil(rayon::current_num_threads().max(1) * 4)
        .max(1);
    let shard_results: Vec<WorkerResult> = binned
        .work_units
        .par_chunks(chunk_len)
        .map(|units| run_bucket_chunk(index, pairs, &binned.sorted_keys, units, cfg))
        .collect();

    finalize_batch_summary(pairs.len(), shard_results, cfg)
}

/// Align a single paired-end fragment `(r1, r2)` and return the selected `(m1, m2)` mates.
#[must_use]
pub fn align_pair_mates(
    index: &VariantSplicedIndex,
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    let mut scratch = AlignScratch::new();
    let (m1, m2) = align_fragment_pair(index, r1, r2, cfg, &mut scratch);
    let Some((u1, u2)) = select_mates_to_merge(m1.as_ref(), m2.as_ref(), cfg) else {
        return (None, None);
    };
    (u1.copied(), u2.copied())
}

fn finalize_batch_summary(
    total_fragments: usize,
    workers: Vec<WorkerResult>,
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let mut shards = Vec::with_capacity(workers.len());
    let mut mapped_fragments = 0usize;
    let mut spliced_fragments = 0usize;
    let mut tier0_verifications = 0usize;
    let mut vcf_alt_phased_fragments = 0usize;
    let mut loci = vec![None; total_fragments];

    for w in workers {
        mapped_fragments += w.counts.mapped;
        spliced_fragments += w.counts.spliced;
        tier0_verifications += w.counts.tier0_hits;
        vcf_alt_phased_fragments += w.counts.alt_phased;
        for (fid, loc) in w.loci {
            if fid < loci.len() {
                loci[fid] = Some(loc);
            }
        }
        shards.push(w.shard);
    }

    let tensor = reduce_splice_shards(&shards);
    let (jaccard_rows, outrigger_events) = rayon::join(
        || compute_fraser2_jaccard(&tensor, cfg.jaccard_pseudocount),
        || extract_outrigger_se_mxe(&tensor, 5_000),
    );

    AlignBatchSummary {
        total_fragments,
        mapped_fragments,
        spliced_fragments,
        tier0_verifications,
        vcf_alt_phased_fragments,
        loci,
        jaccard_rows,
        outrigger_events,
    }
}

fn run_bucket_chunk(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    sorted_keys: &[BucketSortKey],
    units: &[BucketWorkUnit],
    cfg: &AlignConfig,
) -> WorkerResult {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig {
        min_anchor: cfg.min_splice_anchor,
    });
    let mut scratch = AlignScratch::new();
    let mut counts = BatchCounters::default();
    let cap: usize = units.iter().map(|u| u.end - u.start).sum();
    let mut loci = Vec::with_capacity(cap);

    for unit in units {
        for key in &sorted_keys[unit.start..unit.end] {
            let fid = key.frag_id as usize;
            let Some((r1, r2)) = pairs.get(fid) else {
                continue;
            };
            let (m1, m2) = align_fragment_pair(index, r1, r2, cfg, &mut scratch);
            if let Some(mates) = select_mates_to_merge(m1.as_ref(), m2.as_ref(), cfg)
                && let Some(loc) = record_fragment_into_shard(index, mates, &mut shard, &mut counts)
            {
                loci.push((fid, loc));
            }
        }
    }
    WorkerResult {
        shard,
        counts,
        loci,
    }
}

fn align_fragment_pair(
    index: &VariantSplicedIndex,
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    let mut m1 = align_single_mate(index, r1, false, cfg, scratch);
    let prefer_rc = m1.as_ref().is_some_and(|m| !m.is_rc);
    let mut m2 = align_single_mate(index, r2, prefer_rc, cfg, scratch);

    match (m1, m2) {
        (Some(a), None) => {
            m2 = rescue_mate_near_anchor(index, &a, r2, cfg);
        }
        (None, Some(b)) => {
            m1 = rescue_mate_near_anchor(index, &b, r1, cfg);
        }
        (Some(a), Some(b)) if !is_concordant_pair(&a, &b, cfg) => {
            resolve_discordant_mates(index, (r1, r2), (&mut m1, &mut m2), &(a, b), cfg);
        }
        _ => {}
    }
    (m1, m2)
}

fn resolve_discordant_mates(
    index: &VariantSplicedIndex,
    reads: (&PackedRead2Bit, &PackedRead2Bit),
    out: (&mut Option<MateAlignment>, &mut Option<MateAlignment>),
    cur: &(MateAlignment, MateAlignment),
    cfg: &AlignConfig,
) {
    let (r1, r2) = reads;
    let (m1_out, m2_out) = out;
    let (a, b) = cur;
    let r2_near_a = rescue_mate_near_anchor(index, a, r2, cfg);
    let r1_near_b = rescue_mate_near_anchor(index, b, r1, cfg);

    let single_cost = u16::from(a.edit_distance.min(b.edit_distance)) + DISCORDANT_PAIR_PENALTY;
    let cost_a = r2_near_a.map_or(u16::MAX, |m| {
        u16::from(a.edit_distance) + u16::from(m.edit_distance)
    });
    let cost_b = r1_near_b.map_or(u16::MAX, |m| {
        u16::from(m.edit_distance) + u16::from(b.edit_distance)
    });

    if cost_a <= cost_b && cost_a <= single_cost {
        *m2_out = r2_near_a;
    } else if cost_b < cost_a && cost_b <= single_cost {
        *m1_out = r1_near_b;
    }
}

#[inline]
fn is_concordant_pair(a: &MateAlignment, b: &MateAlignment, cfg: &AlignConfig) -> bool {
    if a.chrom_id != b.chrom_id || a.is_rc == b.is_rc {
        return false;
    }
    let gap = if a.end_pos() < b.start_pos() {
        b.start_pos() - a.end_pos()
    } else if b.end_pos() < a.start_pos() {
        a.start_pos() - b.end_pos()
    } else {
        0
    };
    gap <= cfg.max_intron_len.saturating_add(4_000)
}

fn record_fragment_into_shard(
    index: &VariantSplicedIndex,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    shard: &mut SpliceTensorShard,
    stats: &mut BatchCounters,
) -> Option<FragmentLocus> {
    let (use_m1, use_m2) = mates;
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
    let mut juncs = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS * 2];
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut alt_hits, mut best_ed, mut chrom_id) = (0u16, u8::MAX, 0u8);

    for mate in [use_m1, use_m2].into_iter().flatten() {
        chrom_id = mate.chrom_id;
        if mate.tier == RealignTier::Tier0HammingVcf {
            stats.tier0_hits += 1;
        }
        for &sp in mate.spans_slice() {
            spans[s_cnt] = sp;
            s_cnt += 1;
        }
        for &jn in mate.junctions_slice() {
            juncs[j_cnt] = jn;
            j_cnt += 1;
        }
        alt_hits += u16::from(mate.alt_matches);
        best_ed = best_ed.min(mate.edit_distance);
    }
    if s_cnt == 0 {
        return None;
    }

    let start = spans[..s_cnt].iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans[..s_cnt].iter().map(|s| s.end).max().unwrap_or(start);
    let haplotype = if alt_hits > 0 {
        HaplotypeTag::AltH1
    } else if spans_overlap_het_snp(index, chrom_id, &spans[..s_cnt]) {
        HaplotypeTag::RefH2
    } else {
        HaplotypeTag::Unknown
    };
    stats.mapped += 1;
    if j_cnt > 0 {
        stats.spliced += 1;
    }
    if haplotype == HaplotypeTag::AltH1 {
        stats.alt_phased += 1;
    }
    shard.observe_raw(chrom_id, haplotype, &spans[..s_cnt], &juncs[..j_cnt]);

    Some(FragmentLocus {
        chrom_id,
        start,
        end,
        edit_distance: best_ed,
        is_spliced: j_cnt > 0,
    })
}

fn spans_overlap_het_snp(index: &VariantSplicedIndex, chrom_id: u8, spans: &[AlignedSpan]) -> bool {
    let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
        return false;
    };
    if chr.alt_seq.is_empty() {
        return false;
    }
    spans.iter().any(|sp| {
        let (s, e) = (sp.start as usize, sp.end as usize);
        chr.ref_seq.get(s..e) != chr.alt_seq.get(s..e)
    })
}

fn select_mates_to_merge<'a>(
    m1: Option<&'a MateAlignment>,
    m2: Option<&'a MateAlignment>,
    cfg: &AlignConfig,
) -> Option<(Option<&'a MateAlignment>, Option<&'a MateAlignment>)> {
    match (m1, m2) {
        (Some(a), Some(b)) => {
            if is_concordant_pair(a, b, cfg) {
                Some((Some(a), Some(b)))
            } else {
                let mut pick: Option<MateAlignment> = Some(*a);
                update_best_mate(&mut pick, *b);
                let first_won = pick.is_some_and(|p| {
                    p.chrom_id == a.chrom_id && p.start_pos() == a.start_pos() && p.is_rc == a.is_rc
                });
                if first_won {
                    Some((Some(a), None))
                } else {
                    Some((None, Some(b)))
                }
            }
        }
        (Some(a), None) => Some((Some(a), None)),
        (None, Some(b)) => Some((None, Some(b))),
        (None, None) => None,
    }
}

fn align_single_mate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    prefer_rc: bool,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<MateAlignment> {
    if usize::from(read.len) < SYNCMER_K {
        return None;
    }
    let rc = read.revcomp();
    let (first_read, second_read) = if prefer_rc { (&rc, read) } else { (read, &rc) };
    let mut best = try_align_oriented(index, first_read, (prefer_rc, 1), cfg, scratch);
    if best.as_ref().is_some_and(|m| {
        m.edit_distance == 0
            || (m.core_edits == 0
                && usize::from(m.r_end - m.r_start) * 3 >= usize::from(read.len) * 2
                && is_adapter_3p_at(first_read, usize::from(m.r_end)))
    }) {
        return best;
    }
    let min_second_votes = if best
        .as_ref()
        .is_some_and(|m| m.core_edits == 0 && m.edit_distance <= 3)
    {
        2
    } else {
        1
    };
    if let Some(rev) = try_align_oriented(
        index,
        second_read,
        (!prefer_rc, min_second_votes),
        cfg,
        scratch,
    ) {
        update_best_mate(&mut best, rev);
    }
    best
}

fn try_align_oriented(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    ori: (bool, u16),
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<MateAlignment> {
    let (is_rc, min_votes) = ori;
    collect_seed_hits(index, read, scratch);
    if scratch.v_hits.is_empty() && scratch.g_hits.is_empty() {
        return None;
    }

    let mut best: Option<MateAlignment> = None;
    let (v_cands, n_v) = top_virtual_diagonals(&scratch.v_hits);
    for &(win_id, diag, anchor_r) in &v_cands[..n_v] {
        if let Some(cand) =
            verify_virtual_candidate(index, read, (win_id, diag, anchor_r, is_rc), cfg)
        {
            if cand.edit_distance == 0 {
                return Some(cand);
            }
            update_best_mate(&mut best, cand);
        }
    }

    let (g_cands, n_g) = top_genomic_diagonals(&scratch.g_hits, is_rc);
    let mut strong_multi_seed = min_votes > 1
        || best
            .as_ref()
            .is_some_and(|b| b.junc_cnt > 0 && b.edit_distance <= 2 && b.soft_clipped == 0);
    for &(gc, votes) in &g_cands[..n_g] {
        if strong_multi_seed && votes <= 1 {
            break;
        }
        if let Some(cand) = verify_genomic_candidate(index, read, gc, cfg) {
            if cand.edit_distance == 0 {
                return Some(cand);
            }
            if votes >= 3
                && cand.core_edits <= 1
                && (cand.edit_distance <= 3
                    || usize::from(cand.r_end - cand.r_start) * 3 >= usize::from(read.len) * 2)
            {
                strong_multi_seed = true;
            }
            update_best_mate(&mut best, cand);
        }
    }

    if !strong_multi_seed
        && should_try_denovo_split(best.as_ref(), &scratch.g_hits)
        && let Some(rescued) =
            rescue_denovo_split_read(index, read, is_rc, &mut scratch.g_hits, cfg)
    {
        update_best_mate(&mut best, rescued);
    }
    best
}

#[inline]
fn should_try_denovo_split(best: Option<&MateAlignment>, g_hits: &[(u8, u16, u32)]) -> bool {
    if g_hits.len() < 2 {
        return false;
    }
    let Some(b) = best else {
        return true;
    };
    if b.edit_distance < 3 {
        return false;
    }
    if b.core_edits > 0 {
        return true;
    }
    let r_s = usize::from(b.r_start);
    let r_e = usize::from(b.r_end);
    g_hits
        .iter()
        .any(|&(_, rp, _)| usize::from(rp) + 10 < r_s || usize::from(rp) + 11 > r_e)
}

fn collect_seed_hits(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    scratch: &mut AlignScratch,
) {
    extract_2bit_syncmers_into(read, &mut scratch.syncmers);
    scratch.g_hits.clear();
    scratch.v_hits.clear();
    if scratch.syncmers.is_empty() {
        return;
    }
    let view = index.hash_index.as_view();
    for sm in &scratch.syncmers {
        scratch.raw_hits.clear();
        let q = ProbeQuery::new(sm.canonical_hash, 0, true);
        let cnt = probe_query_into(view, &q, MAX_SEED_OCCURRENCES, &mut scratch.raw_hits);
        if cnt > MAX_SEED_OCCURRENCES {
            continue;
        }
        for rec in &scratch.raw_hits {
            if rec.is_revcomp() != sm.is_revcomp {
                continue;
            }
            let fc = rec.flat_coord();
            if fc >= VIRTUAL_COORD_BASE {
                let (win_id, tpl_pos) = unpack_virtual_coord(fc);
                scratch
                    .v_hits
                    .push((win_id, i32::from(tpl_pos) - i32::from(sm.pos), sm.pos));
            } else if let Some((cid, g_pos)) = index.resolve_genomic_coord(fc) {
                scratch.g_hits.push((cid, sm.pos, g_pos));
            }
        }
    }
}

fn top_virtual_diagonals(v_hits: &[(u32, i32, u16)]) -> ([(u32, i32, u16); 4], usize) {
    // `(win_id, diag, first_r, last_r, votes)`
    let mut ranked = [(0u32, 0i32, 0u16, 0u16, 0u16); 32];
    let mut n = 0usize;
    for &(wid, diag, r_pos) in v_hits {
        if let Some(slot) = ranked[..n]
            .iter_mut()
            .find(|s| s.0 == wid && (s.1 - diag).abs() <= 6)
        {
            if r_pos > slot.3 {
                slot.3 = r_pos;
                slot.4 = slot.4.saturating_add(1);
            }
            if r_pos < slot.2 {
                slot.1 = diag;
                slot.2 = r_pos;
            }
        } else if n < ranked.len() {
            ranked[n] = (wid, diag, r_pos, r_pos, 1);
            n += 1;
        }
    }
    ranked[..n].sort_unstable_by_key(|a| core::cmp::Reverse(a.4));
    let take = n.min(4);
    let mut out = [(0u32, 0i32, 0u16); 4];
    for (dst, src) in out.iter_mut().zip(&ranked[..take]) {
        *dst = (src.0, src.1, src.2);
    }
    (out, take)
}

#[derive(Copy, Clone, Default)]
struct DiagAcc {
    cid: u8,
    diag1: i64,
    anchor1: u16,
    diag2: i64,
    anchor2: u16,
    last_r: u16,
    votes: u16,
}

fn top_genomic_diagonals(
    g_hits: &[(u8, u16, u32)],
    is_rc: bool,
) -> ([(GenomicCand, u16); 6], usize) {
    let mut ranked = [DiagAcc::default(); 32];
    let mut n = 0usize;
    for &(cid, r_pos, g_pos) in g_hits {
        let diag = i64::from(g_pos) - i64::from(r_pos);
        if let Some(slot) = ranked[..n]
            .iter_mut()
            .find(|s| s.cid == cid && (s.diag1 - diag).abs() <= 12)
        {
            if r_pos > slot.last_r {
                slot.last_r = r_pos;
                slot.votes = slot.votes.saturating_add(1);
                if diag != slot.diag1 {
                    (slot.diag2, slot.anchor2) = (diag, r_pos);
                }
            }
        } else if n < ranked.len() {
            ranked[n] = DiagAcc {
                cid,
                diag1: diag,
                anchor1: r_pos,
                diag2: diag,
                anchor2: r_pos,
                last_r: r_pos,
                votes: 1,
            };
            n += 1;
        }
    }
    ranked[..n].sort_unstable_by_key(|a| core::cmp::Reverse(a.votes));
    let take = n.min(6);
    let mut out = [(GenomicCand::empty(is_rc), 0u16); 6];
    for (dst, src) in out.iter_mut().zip(&ranked[..take]) {
        *dst = (
            GenomicCand {
                chrom_id: src.cid,
                is_rc,
                diag1: src.diag1,
                anchor1: src.anchor1,
                diag2: src.diag2,
                anchor2: src.anchor2,
            },
            src.votes,
        );
    }
    (out, take)
}
