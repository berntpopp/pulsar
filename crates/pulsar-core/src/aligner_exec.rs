//! Multi-threaded RY-binned zero-allocation execution engine for [`VariantSplicedIndex`].

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{VIRTUAL_COORD_BASE, VariantSplicedIndex, unpack_virtual_coord};
use crate::aligner_denovo::{
    dedup_mate_ase_spans, rescue_denovo_split_read, rescue_mate_near_anchor,
};
use crate::aligner_rescue::is_adapter_3p_at;
use crate::aligner_verify::{
    GenomicCand, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, update_best_mate,
    verify_genomic_candidate, verify_virtual_candidate,
};
use crate::binning::{BinningConfig, BucketWorkUnit, two_stage_radix_bin};
use crate::index::{ProbeQuery, PulsarHashRecord, probe_query_into};
pub use crate::quant_diff::{CalledVariant, VariantClassification};
use crate::quant_diff::{finalize_vcf_variant_calls, record_vcf_snp_obs};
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

/// Maximum seed occurrences retained per syncmer probe before high-copy repeat filtering.
pub const MAX_SEED_OCCURRENCES: usize = 32;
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
        let s = read_len.div_euclid(11);
        if s > self.max_edits {
            s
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
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentLocus {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub edit_distance: u8,
    pub is_spliced: bool,
}

/// Complete batch alignment, genotyping, and inline `FRASER 2.0` / `Outrigger` output.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct AlignBatchSummary {
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub tier0_verifications: usize,
    pub vcf_alt_phased_fragments: usize,
    pub loci: Vec<Option<FragmentLocus>>,
    pub jaccard_rows: Vec<Fraser2JaccardRow>,
    pub outrigger_events: OutriggerEventSummary,
    #[serde(default)]
    pub variant_calls: Vec<CalledVariant>,
}

#[derive(Default)]
struct AlignScratch {
    syncmers: Vec<Syncmer2Bit>,
    raw_hits: Vec<PulsarHashRecord>,
    g_hits: Vec<(u8, u16, u32)>,
    v_hits: Vec<(u32, i32, u16)>,
    opp_hits: Vec<(u16, u16, u32)>,
}

#[derive(Default)]
struct BatchCounters {
    mapped: usize,
    spliced: usize,
    tier0_hits: usize,
    alt_phased: usize,
    snp_counts: FxHashMap<(u8, u32), (u32, u32)>,
}

type WorkerOut = (
    SpliceTensorShard,
    BatchCounters,
    Vec<(usize, FragmentLocus)>,
);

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
            extract_fragment_sort_key(r1, r2, u32::try_from(i).unwrap_or(u32::MAX))
        })
        .collect();
    let binned = two_stage_radix_bin(&keys, BinningConfig::default());
    let threads = rayon::current_num_threads().max(1);
    let chunk_len = binned.work_units.len().div_ceil(threads * 4).max(1);
    let shard_results: Vec<WorkerOut> = binned
        .work_units
        .par_chunks(chunk_len)
        .map(|u| run_bucket_chunk(index, pairs, &binned.sorted_keys, u, cfg))
        .collect();
    finalize_batch_summary(index, pairs.len(), shard_results, cfg)
}

/// Align a single paired-end fragment `(r1, r2)` and return the selected `(m1, m2)` mates.
#[must_use]
pub fn align_pair_mates(
    index: &VariantSplicedIndex,
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    let mut scratch = AlignScratch::default();
    align_fragment_pair(index, r1, r2, cfg, &mut scratch)
}

/// Align a paired-end fragment of arbitrary length (`> 192` bp tiled via [`crate::realign::align_tiled_short_read`]).
#[must_use]
pub fn align_paired_reads_any_len(
    index: &VariantSplicedIndex,
    r1: (&[u8], &[u8]),
    r2: (&[u8], &[u8]),
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    if r1.0.len() <= 192 && r2.0.len() <= 192 {
        let p1 = PackedRead2Bit::from_ascii(r1.0, r1.1);
        let p2 = PackedRead2Bit::from_ascii(r2.0, r2.1);
        return align_pair_mates(index, &p1, &p2, cfg);
    }
    let mut m1 = crate::realign::align_tiled_short_read(index, r1.0, r1.1, cfg);
    let mut m2 = crate::realign::align_tiled_short_read(index, r2.0, r2.1, cfg);
    if let (Some(a), Some(b)) = (&mut m1, &mut m2)
        && is_concordant_pair(a, b, cfg)
    {
        let nh = a.nh.max(b.nh).max(1);
        (a.nh, b.nh) = (nh, nh);
    }
    (m1, m2)
}

fn finalize_batch_summary(
    index: &VariantSplicedIndex,
    total_fragments: usize,
    workers: Vec<WorkerOut>,
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let mut out = AlignBatchSummary {
        total_fragments,
        loci: vec![None; total_fragments],
        ..AlignBatchSummary::default()
    };
    let mut shards = Vec::with_capacity(workers.len());
    let mut snp_maps = Vec::with_capacity(workers.len());
    for (shard, counts, loci) in workers {
        out.mapped_fragments += counts.mapped;
        out.spliced_fragments += counts.spliced;
        out.tier0_verifications += counts.tier0_hits;
        out.vcf_alt_phased_fragments += counts.alt_phased;
        snp_maps.push(counts.snp_counts);
        for (fid, loc) in loci {
            if let Some(slot) = out.loci.get_mut(fid) {
                *slot = Some(loc);
            }
        }
        shards.push(shard);
    }
    let tensor = reduce_splice_shards(&shards);
    (out.jaccard_rows, out.outrigger_events) = rayon::join(
        || compute_fraser2_jaccard(&tensor, cfg.jaccard_pseudocount),
        || extract_outrigger_se_mxe(&tensor, 5_000),
    );
    out.variant_calls = finalize_vcf_variant_calls(&index.chroms, snp_maps);
    out
}

fn run_bucket_chunk(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    sorted_keys: &[BucketSortKey],
    units: &[BucketWorkUnit],
    cfg: &AlignConfig,
) -> WorkerOut {
    let min_anchor = cfg.min_splice_anchor;
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig { min_anchor });
    let mut scratch = AlignScratch::default();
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
    (shard, counts, loci)
}

fn align_fragment_pair(
    index: &VariantSplicedIndex,
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    let mut m1 = align_single_mate(index, r1, None, cfg, scratch);
    let mut m2 = align_single_mate(index, r2, m1.as_ref(), cfg, scratch);

    match (m1, m2) {
        (Some(a), None) => m2 = rescue_mate_near_anchor(index, &a, r2, cfg),
        (None, Some(b)) => m1 = rescue_mate_near_anchor(index, &b, r1, cfg),
        (Some(a), Some(b)) if !is_concordant_pair(&a, &b, cfg) => {
            resolve_discordant_mates(index, (r1, r2), (&mut m1, &mut m2), &(a, b), cfg);
        }
        _ => {}
    }
    if let (Some(a), Some(b)) = (&mut m1, &mut m2)
        && is_concordant_pair(a, b, cfg)
    {
        let nh = a.nh.max(b.nh).max(1);
        (a.nh, b.nh) = (nh, nh);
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

    let (ea, eb) = (u16::from(a.edit_distance), u16::from(b.edit_distance));
    let single_cost = ea.min(eb) + DISCORDANT_PAIR_PENALTY;
    let cost_a = r2_near_a.map_or(u16::MAX, |m| ea + u16::from(m.edit_distance));
    let cost_b = r1_near_b.map_or(u16::MAX, |m| u16::from(m.edit_distance) + eb);
    if r2_near_a.is_some() && cost_a <= cost_b && cost_a <= single_cost {
        *m2_out = r2_near_a;
    } else if r1_near_b.is_some() && cost_b < cost_a && cost_b <= single_cost {
        *m1_out = r1_near_b;
    }
}

#[inline]
fn is_concordant_pair(a: &MateAlignment, b: &MateAlignment, cfg: &AlignConfig) -> bool {
    a.is_proper_pair_with_max(b, cfg.max_intron_len as usize)
}

fn record_fragment_into_shard(
    index: &VariantSplicedIndex,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    shard: &mut SpliceTensorShard,
    stats: &mut BatchCounters,
) -> Option<FragmentLocus> {
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
    let mut juncs = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS * 2];
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut alt_hits, mut best_ed, mut chrom_id) = (0u16, u8::MAX, 0u8);
    for mate in [mates.0, mates.1].into_iter().flatten() {
        chrom_id = mate.chrom_id;
        stats.tier0_hits += usize::from(mate.tier == RealignTier::Tier0HammingVcf);
        for &sp in mate.spans_slice() {
            (spans[s_cnt], s_cnt) = (sp, s_cnt + 1);
        }
        for &jn in mate.junctions_slice() {
            (juncs[j_cnt], j_cnt) = (jn, j_cnt + 1);
        }
        alt_hits += u16::from(mate.alt_matches);
        best_ed = best_ed.min(mate.edit_distance);
    }
    if s_cnt == 0 {
        return None;
    }
    let start = spans[..s_cnt].iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans[..s_cnt].iter().map(|s| s.end).max().unwrap_or(start);
    let mut ase_spans = spans;
    let (ase_cnt, dup) = dedup_mate_ase_spans(index, chrom_id, mates, &mut ase_spans, s_cnt);
    let snps = &mut stats.snp_counts;
    let hap = record_vcf_snp_obs(index, chrom_id, &ase_spans[..ase_cnt], alt_hits - dup, snps);
    stats.mapped += 1;
    stats.spliced += usize::from(j_cnt > 0);
    stats.alt_phased += usize::from(hap == HaplotypeTag::AltH1);
    shard.observe_raw(chrom_id, hap, &spans[..s_cnt], &juncs[..j_cnt]);
    Some(FragmentLocus {
        chrom_id,
        start,
        end,
        edit_distance: best_ed,
        is_spliced: j_cnt > 0,
    })
}

fn select_mates_to_merge<'a>(
    m1: Option<&'a MateAlignment>,
    m2: Option<&'a MateAlignment>,
    cfg: &AlignConfig,
) -> Option<(Option<&'a MateAlignment>, Option<&'a MateAlignment>)> {
    match (m1, m2) {
        (Some(a), Some(b)) if is_concordant_pair(a, b, cfg) => Some((Some(a), Some(b))),
        (Some(a), Some(b)) => {
            let mut pick = Some(*a);
            update_best_mate(&mut pick, *b);
            let a_key = (a.chrom_id, a.start_pos(), a.is_rc);
            let keep_a = pick.is_some_and(|p| (p.chrom_id, p.start_pos(), p.is_rc) == a_key);
            Some(if keep_a {
                (Some(a), None)
            } else {
                (None, Some(b))
            })
        }
        (None, None) => None,
        other => Some(other),
    }
}

#[inline]
fn should_accept_first_orientation(
    best: &MateAlignment,
    first_read: &PackedRead2Bit,
    mate_anchor: Option<&MateAlignment>,
    cfg: &AlignConfig,
) -> bool {
    best.edit_distance == 0
        || (best.core_edits == 0
            && usize::from(best.r_end - best.r_start) * 3 >= usize::from(first_read.len) * 2
            && is_adapter_3p_at(first_read, usize::from(best.r_end)))
        || (mate_anchor.is_some_and(|a| is_concordant_pair(a, best, cfg))
            && best.edit_distance <= 3)
}

fn align_single_mate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    mate_anchor: Option<&MateAlignment>,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<MateAlignment> {
    if usize::from(read.len) < SYNCMER_K {
        return None;
    }
    let prefer_rc = mate_anchor.is_some_and(|m| !m.is_rc);
    let rc_first = prefer_rc.then(|| read.revcomp());
    let first_read = rc_first.as_ref().unwrap_or(read);
    collect_seed_hits(index, first_read, scratch);
    let mut best = try_align_oriented(index, first_read, (prefer_rc, 1), cfg, scratch);
    let dom = scratch.g_hits.len().max(scratch.v_hits.len());
    if (scratch.opp_hits.len() < dom
        && best
            .as_ref()
            .is_some_and(|b| should_accept_first_orientation(b, first_read, mate_anchor, cfg)))
        || scratch.opp_hits.is_empty()
    {
        return best;
    }
    let multi = best
        .as_ref()
        .is_some_and(|m| m.core_edits == 0 && m.soft_clipped == 0 && m.edit_distance <= 3);
    let min_second_votes = if multi { 2 } else { 1 };
    let rc_second = (!prefer_rc).then(|| read.revcomp());
    let second_read = rc_second.as_ref().unwrap_or(read);
    populate_opp_seed_hits(index, second_read.len, scratch);
    let ori2 = (!prefer_rc, min_second_votes);
    if let Some(rev) = try_align_oriented(index, second_read, ori2, cfg, scratch) {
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
    if scratch.v_hits.is_empty() && scratch.g_hits.is_empty() {
        return None;
    }

    let mut best: Option<MateAlignment> = None;
    let (v_cands, n_v) = top_virtual_diagonals(&scratch.v_hits);
    for &(win_id, diag, anchor_r) in &v_cands[..n_v] {
        if let Some(cand) =
            verify_virtual_candidate(index, read, (win_id, diag, anchor_r, is_rc), cfg)
        {
            update_best_mate(&mut best, cand);
        }
    }

    let (g_cands, n_g) = top_genomic_diagonals(&scratch.g_hits, is_rc);
    let top_votes = g_cands[0].1;
    let mut strong_multi_seed = min_votes > 1
        || best
            .as_ref()
            .is_some_and(|b| b.junc_cnt > 0 && b.edit_distance <= 2 && b.soft_clipped == 0);
    for &(gc, votes) in &g_cands[..n_g] {
        if strong_multi_seed && votes <= 1 && votes < top_votes {
            break;
        }
        if is_redundant_exon_diag(best.as_ref(), &gc) {
            continue;
        }
        if let Some(cand) = verify_genomic_candidate(index, read, gc, cfg) {
            if is_strong_genomic_cand(&cand, votes, read.len) {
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
fn is_redundant_exon_diag(best: Option<&MateAlignment>, gc: &GenomicCand) -> bool {
    let Some(b) = best else { return false };
    if b.junc_cnt == 0 || b.soft_clipped > 0 || b.edit_distance > 0 || gc.chrom_id != b.chrom_id {
        return false;
    }
    let diag_5p = i64::from(b.start_pos()) - i64::from(b.r_start);
    let diag_3p = i64::from(b.end_pos()) - i64::from(b.r_end);
    (gc.diag1 - diag_5p).abs() <= 2 || (gc.diag1 - diag_3p).abs() <= 2
}

#[inline]
const fn is_strong_genomic_cand(cand: &MateAlignment, votes: u16, read_len: u8) -> bool {
    votes >= 3
        && cand.core_edits <= 1
        && cand.soft_clipped < 8
        && (cand.edit_distance <= 3
            || (cand.r_end - cand.r_start) as usize * 3 >= read_len as usize * 2)
}

#[inline]
fn should_try_denovo_split(best: Option<&MateAlignment>, g_hits: &[(u8, u16, u32)]) -> bool {
    let Some(b) = best else {
        return g_hits.len() >= 2;
    };
    if g_hits.len() < 2 || b.edit_distance < 3 {
        return false;
    }
    let (r_s, r_e) = (usize::from(b.r_start), usize::from(b.r_end));
    b.core_edits > 0
        || g_hits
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
    scratch.opp_hits.clear();
    if scratch.syncmers.is_empty() {
        return;
    }
    let view = index.hash_index.as_view();
    for (sm_idx, sm) in scratch.syncmers.iter().enumerate() {
        scratch.raw_hits.clear();
        let q = ProbeQuery::new(sm.canonical_hash, 0, true);
        let cnt = probe_query_into(view, &q, MAX_SEED_OCCURRENCES, &mut scratch.raw_hits);
        if cnt > MAX_SEED_OCCURRENCES {
            continue;
        }
        #[expect(clippy::cast_possible_truncation, reason = "syncmers.len() < 192")]
        let idx_u16 = sm_idx as u16;
        for rec in &scratch.raw_hits {
            let fc = rec.flat_coord();
            if rec.is_revcomp() != sm.is_revcomp {
                scratch.opp_hits.push((idx_u16, sm.pos, fc));
                continue;
            }
            push_seed_hit(index, fc, sm.pos, &mut scratch.v_hits, &mut scratch.g_hits);
        }
    }
}

fn populate_opp_seed_hits(index: &VariantSplicedIndex, read_len: u8, scratch: &mut AlignScratch) {
    scratch.g_hits.clear();
    scratch.v_hits.clear();
    let max_pos = u16::from(read_len).saturating_sub(21);
    let mut end = scratch.opp_hits.len();
    while end > 0 {
        let sm_idx = scratch.opp_hits[end - 1].0;
        let mut start = end - 1;
        while start > 0 && scratch.opp_hits[start - 1].0 == sm_idx {
            start -= 1;
        }
        for &(_, sm_pos, fc) in &scratch.opp_hits[start..end] {
            let rc_pos = max_pos.saturating_sub(sm_pos);
            push_seed_hit(index, fc, rc_pos, &mut scratch.v_hits, &mut scratch.g_hits);
        }
        end = start;
    }
}

#[inline]
fn push_seed_hit(
    index: &VariantSplicedIndex,
    fc: u32,
    r_pos: u16,
    v_hits: &mut Vec<(u32, i32, u16)>,
    g_hits: &mut Vec<(u8, u16, u32)>,
) {
    if fc >= VIRTUAL_COORD_BASE {
        let (win_id, tpl_pos) = unpack_virtual_coord(fc);
        v_hits.push((win_id, i32::from(tpl_pos) - i32::from(r_pos), r_pos));
    } else if let Some((cid, g_pos)) = index.resolve_genomic_coord(fc) {
        g_hits.push((cid, r_pos, g_pos));
    }
}

type DiagSlot<Id> = (Id, i64, u16, i64, u16, u16, u16);

fn insert_diag_hit<Id: Copy + Eq>(
    slots: &mut [DiagSlot<Id>; 32],
    state: &mut (usize, usize),
    id: Id,
    diag: i64,
    r_pos: u16,
) {
    let (n, cur) = state;
    if let Some(s) = slots[..*n]
        .iter_mut()
        .find(|s| s.0 == id && (s.1 - diag).abs() <= 12)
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

fn top_virtual_diagonals(v_hits: &[(u32, i32, u16)]) -> ([(u32, i32, u16); 4], usize) {
    let mut slots = [DiagSlot::<u32>::default(); 32];
    let mut state = (0usize, 0usize);
    for &(wid, diag, r_pos) in v_hits {
        insert_diag_hit(&mut slots, &mut state, wid, i64::from(diag), r_pos);
    }
    let n = state.0;
    slots[..n].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let take = n.min(4);
    let mut out = [(0u32, 0i32, 0u16); 4];
    for (dst, s) in out.iter_mut().zip(&slots[..take]) {
        *dst = (s.0, i32::try_from(s.1).unwrap_or(0), s.2);
    }
    (out, take)
}

fn top_genomic_diagonals(
    g_hits: &[(u8, u16, u32)],
    is_rc: bool,
) -> ([(GenomicCand, u16); 6], usize) {
    let mut slots = [DiagSlot::<u8>::default(); 32];
    let mut state = (0usize, 0usize);
    for &(cid, r_pos, g_pos) in g_hits {
        let diag = i64::from(g_pos) - i64::from(r_pos);
        insert_diag_hit(&mut slots, &mut state, cid, diag, r_pos);
    }
    let n = state.0;
    slots[..n].sort_unstable_by_key(|a| core::cmp::Reverse((a.6, a.5.saturating_sub(a.2))));
    let take = n.min(6);
    let mut out = [(GenomicCand::empty(is_rc), 0u16); 6];
    for (dst, s) in out.iter_mut().zip(&slots[..take]) {
        *dst = (GenomicCand::new(s.0, is_rc, (s.1, s.2), (s.3, s.4)), s.6);
    }
    (out, take)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};
    use crate::seq::mix64;

    #[test]
    fn opp_hits_matches_direct_rc_seed_hits() {
        let seq: Vec<u8> = (0..1_200u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x1234_5678) & 3) as usize])
            .collect();
        let ctg = IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        };
        let exons = vec![(100, 350), (600, 900)];
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons,
        };
        let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
        let (mut s1, mut s2) = (AlignScratch::default(), AlignScratch::default());
        let spliced = [&seq[260..350], &seq[600..610]].concat();
        for raw in [&seq[120..220], &spliced[..], &seq[620..720]] {
            let r = PackedRead2Bit::from_ascii(raw, &[b'I'; 100]);
            let rc = r.revcomp();
            for (a, b) in [(&r, &rc), (&rc, &r)] {
                collect_seed_hits(&idx, a, &mut s1);
                populate_opp_seed_hits(&idx, b.len, &mut s1);
                collect_seed_hits(&idx, b, &mut s2);
                assert_eq!((&s1.v_hits, &s1.g_hits), (&s2.v_hits, &s2.g_hits));
            }
        }
    }

    #[test]
    fn top_diagonals_evicts_single_hit_noise_when_32_slots_full() {
        let mut g_hits: Vec<(u8, u16, u32)> =
            (0..40u32).map(|i| (0u8, 0u16, 1_000 + i * 100)).collect();
        g_hits.extend([(0, 10, 50_010), (0, 60, 50_060)]);
        let (g_top, n_g) = top_genomic_diagonals(&g_hits, false);
        assert_eq!((n_g, g_top[0].0.diag1, g_top[0].1), (6, 50_000, 2));

        let mut v_hits: Vec<(u32, i32, u16)> = (0..40i32).map(|i| (0u32, i * 30, 0u16)).collect();
        v_hits.extend([(7, 120, 10), (7, 120, 50)]);
        let (v_top, n_v) = top_virtual_diagonals(&v_hits);
        assert_eq!((n_v, v_top[0]), (4, (7, 120, 10)));
    }
}
