//! Multi-threaded RY-binned zero-allocation execution engine for [`VariantSplicedIndex`].

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{
    VIRTUAL_COORD_BASE, VariantSplicedIndex, is_excessive_genomic_repeat, unpack_virtual_coord,
};
use crate::aligner_denovo::{
    dedup_mate_ase_spans, rescue_denovo_split_read, rescue_mate_near_anchor, tag_mate_haplotype,
};
use crate::aligner_rescue::is_adapter_3p_at;
use crate::aligner_site_pair::price_shift;
use crate::aligner_verify::{
    BestMateTracker, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, cmp_mate_quality,
    is_redundant_exon_diag, is_strong_genomic_cand, observe_mate_cand, top_genomic_diagonals,
    top_virtual_diagonals, verify_genomic_candidate, verify_virtual_candidate,
};
use crate::binning::{BinningConfig, BucketWorkUnit, two_stage_radix_bin};
use crate::index::{ProbeQuery, PulsarHashRecord, probe_query_into};
use crate::junction_learn::supports_junction;
use crate::quant_diff::finalize_vcf_variant_calls;
pub use crate::quant_diff::{CalledVariant, VariantClassification};
use crate::quant_vcf_ase::record_vcf_snp_obs;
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
const STREAM_MERGE_PARTS: u64 = 64; // streaming splice accumulator key partitions, merged in parallel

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

#[derive(Debug, Default)]
struct BatchCounters {
    mapped: usize,
    spliced: usize,
    tier0_hits: usize,
    alt_phased: usize,
    snp_counts: FxHashMap<(u8, u32), (u32, u32)>,
}

impl BatchCounters {
    fn merge_from(&mut self, other: Self) {
        self.mapped += other.mapped;
        self.spliced += other.spliced;
        self.tier0_hits += other.tier0_hits;
        self.alt_phased += other.alt_phased;
        for (k, (r, a)) in other.snp_counts {
            let e = self.snp_counts.entry(k).or_insert((0, 0));
            *e = (e.0 + r, e.1 + a);
        }
    }
}

type WorkerOut = (
    SpliceTensorShard,
    BatchCounters,
    Vec<(usize, FragmentLocus)>,
);

/// Streaming paired-end alignment accumulator sharing [`align_paired_batch`] ASE-dedup and genotyping.
#[derive(Debug)]
pub struct PairedStreamState(
    Vec<SpliceTensorShard>,
    BatchCounters,
    Vec<Option<FragmentLocus>>,
);

impl PairedStreamState {
    /// Initialize a streaming paired-end alignment accumulator for `cfg`.
    #[must_use]
    pub fn new(cfg: &AlignConfig) -> Self {
        let min_anchor = cfg.min_splice_anchor;
        let shard = |_| SpliceTensorShard::new(SpliceTensorConfig { min_anchor });
        Self(
            (0..STREAM_MERGE_PARTS).map(shard).collect(),
            BatchCounters::default(),
            Vec::new(),
        )
    }

    /// Align `pairs` in parallel and record fragment observations into the streaming summary state.
    pub fn align_and_record_chunk(
        &mut self,
        index: &VariantSplicedIndex,
        pairs: &[(PackedRead2Bit, PackedRead2Bit)],
        cfg: &AlignConfig,
        out_mates: &mut Vec<(Option<MateAlignment>, Option<MateAlignment>)>,
    ) {
        let map_pair = |s: &mut _, (r1, r2): &_| align_fragment_pair(index, r1, r2, cfg, s);
        pairs
            .par_iter()
            .map_init(AlignScratch::default, map_pair)
            .collect_into_vec(out_mates);
        self.record_mates(index, out_mates, cfg);
    }

    /// Record already-aligned fragment `mates` (e.g. tiled `> 192 bp` reads) into the streaming summary state.
    pub fn record_mates(
        &mut self,
        index: &VariantSplicedIndex,
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        cfg: &AlignConfig,
    ) {
        let min_anchor = cfg.min_splice_anchor;
        let sub_outs: Vec<(SpliceTensorShard, BatchCounters, Vec<Option<FragmentLocus>>)> = mates
            .par_chunks(1_024)
            .map(|chunk| {
                let mut shard = SpliceTensorShard::new(SpliceTensorConfig { min_anchor });
                let mut counts = BatchCounters::default();
                let loci = chunk
                    .iter()
                    .map(|(m1, m2)| {
                        select_mates_to_merge(m1.as_ref(), m2.as_ref(), cfg).and_then(|m| {
                            record_fragment_into_shard(index, m, &mut shard, &mut counts)
                        })
                    })
                    .collect();
                (shard, counts, loci)
            })
            .collect();
        // Integer sums over disjoint key partitions: same totals as one serial merge, in parallel.
        self.0.par_iter_mut().enumerate().for_each(|(part, acc)| {
            for (shard, _, _) in &sub_outs {
                acc.merge_part_from(shard, part as u64, STREAM_MERGE_PARTS);
            }
        });
        for (_, counts, sub_loci) in sub_outs {
            self.1.merge_from(counts);
            self.2.extend(sub_loci);
        }
    }

    /// Finalize inline `FRASER 2.0` / `Outrigger` splicing and `VCF` genotyping summaries.
    #[must_use]
    pub fn finish(self, index: &VariantSplicedIndex, cfg: &AlignConfig) -> AlignBatchSummary {
        let mut workers: Vec<WorkerOut> = self
            .0
            .into_iter()
            .map(|s| (s, BatchCounters::default(), Vec::new()))
            .collect();
        if let Some(first) = workers.first_mut() {
            first.1 = self.1;
        }
        finalize_batch_summary(index, self.2, workers, cfg)
    }
}

/// Align a batch of paired-end fragments `(R1, R2)` end-to-end across Rayon threads.
#[must_use]
pub fn align_paired_batch(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let key_fn = |(i, (r1, r2)): (usize, &_)| {
        extract_fragment_sort_key(r1, r2, u32::try_from(i).unwrap_or(u32::MAX))
    };
    let keys: Vec<BucketSortKey> = pairs.par_iter().enumerate().map(key_fn).collect();
    let binned = two_stage_radix_bin(&keys, BinningConfig::default());
    let threads = rayon::current_num_threads().max(1);
    let chunk_len = binned.work_units.len().div_ceil(threads * 4).max(1);
    let shard_results: Vec<WorkerOut> = binned
        .work_units
        .par_chunks(chunk_len)
        .map(|u| run_bucket_chunk(index, pairs, &binned.sorted_keys, u, cfg))
        .collect();
    finalize_batch_summary(index, vec![None; pairs.len()], shard_results, cfg)
}

/// Align a single paired-end fragment `(r1, r2)` and return the selected `(m1, m2)` mates.
#[must_use]
pub fn align_pair_mates(
    index: &VariantSplicedIndex,
    r1: &PackedRead2Bit,
    r2: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> (Option<MateAlignment>, Option<MateAlignment>) {
    align_fragment_pair(index, r1, r2, cfg, &mut AlignScratch::default())
}

fn finalize_batch_summary(
    index: &VariantSplicedIndex,
    loci: Vec<Option<FragmentLocus>>,
    workers: Vec<WorkerOut>,
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let mut out = AlignBatchSummary {
        total_fragments: loci.len(),
        loci,
        ..AlignBatchSummary::default()
    };
    let (mut shards, mut snp_maps) = (
        Vec::with_capacity(workers.len()),
        Vec::with_capacity(workers.len()),
    );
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
    let (mut scratch, mut counts) = (AlignScratch::default(), BatchCounters::default());
    let mut loci = Vec::with_capacity(units.iter().map(|u| u.end - u.start).sum());
    let mut prev = None;
    for unit in units {
        for key in &sorted_keys[unit.start..unit.end] {
            let fid = key.frag_id as usize;
            let Some(&(r1, r2)) = pairs.get(fid) else {
                continue;
            };
            let (m1, m2) = match prev {
                Some((p1, p2, m1, m2)) if p1 == r1 && p2 == r2 => (m1, m2),
                _ => {
                    let res = align_fragment_pair(index, &r1, &r2, cfg, &mut scratch);
                    prev = Some((r1, r2, res.0, res.1));
                    res
                }
            };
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
    if r2.len == 0 {
        tag_mate_haplotype(index, r1, &mut m1);
        return (m1, None);
    }
    let mut m2 = align_single_mate(index, r2, m1.as_ref(), cfg, scratch);

    match (m1, m2) {
        (Some(a), None) => m2 = rescue_mate_near_anchor(index, &a, r2, cfg),
        (None, Some(b)) => m1 = rescue_mate_near_anchor(index, &b, r1, cfg),
        (Some(a), Some(b)) if !is_concordant_pair(&a, &b, cfg) => {
            resolve_discordant_mates(index, (r1, r2), (&mut m1, &mut m2), &(a, b), cfg);
        }
        (Some(a), Some(b)) => {
            if let Some(r1_res) = try_reanchor_mate(index, &b, r1, &a, cfg) {
                m1 = Some(r1_res);
            } else if let Some(r2_res) = try_reanchor_mate(index, &a, r2, &b, cfg) {
                m2 = Some(r2_res);
            }
        }
        _ => {}
    }
    tag_mate_haplotype(index, r1, &mut m1);
    tag_mate_haplotype(index, r2, &mut m2);
    if let (Some(a), Some(b)) = (&mut m1, &mut m2)
        && is_concordant_pair(a, b, cfg)
    {
        let nh = a.nh.max(b.nh).max(1);
        (a.nh, b.nh) = (nh, nh);
    }
    (m1, m2)
}

fn try_reanchor_mate(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_read: &PackedRead2Bit,
    cur: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    (cur.nh > 1 && anchor.nh == 1)
        .then(|| rescue_mate_near_anchor(index, anchor, mate_read, cfg))
        .flatten()
        .filter(|m| cmp_mate_quality(m, cur).is_le() && is_concordant_pair(anchor, m, cfg))
}

fn resolve_discordant_mates(
    index: &VariantSplicedIndex,
    (r1, r2): (&PackedRead2Bit, &PackedRead2Bit),
    (m1_out, m2_out): (&mut Option<MateAlignment>, &mut Option<MateAlignment>),
    (a, b): &(MateAlignment, MateAlignment),
    cfg: &AlignConfig,
) {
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
        for &jn in mate
            .junctions_slice()
            .iter()
            .filter(|j| supports_junction(&index.chroms, mate, j))
        {
            (juncs[j_cnt], j_cnt) = (jn, j_cnt + 1);
        }
        alt_hits += u16::from(mate.alt_matches & 0x7F);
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

/// Select which mate alignments contribute to the inline splice tensor and ASE counts.
/// Concordant proper pairs merge both `(m1, m2)`; discordant pairs contribute only the lower-edit mate
/// to prevent chimeric double-counting in `SpliceTensorShard`, while [`align_pair_mates`] returns both for SAM/BAM.
fn select_mates_to_merge<'a>(
    m1: Option<&'a MateAlignment>,
    m2: Option<&'a MateAlignment>,
    cfg: &AlignConfig,
) -> Option<(Option<&'a MateAlignment>, Option<&'a MateAlignment>)> {
    match (m1, m2) {
        (Some(a), Some(b)) if is_concordant_pair(a, b, cfg) => Some((Some(a), Some(b))),
        (Some(a), Some(b)) if cmp_mate_quality(a, b).is_le() => Some((Some(a), None)),
        (Some(_), Some(b)) => Some((None, Some(b))),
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
    let mut best = try_align_oriented(index, first_read, (prefer_rc, 1, mate_anchor), cfg, scratch);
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
    let ori2 = (!prefer_rc, min_second_votes, mate_anchor);
    if let Some(rev) = try_align_oriented(index, second_read, ori2, cfg, scratch) {
        let mut tr = BestMateTracker::default();
        tr.best = best;
        observe_mate_cand(&mut tr, rev, mate_anchor, cfg);
        best = tr.best;
    }
    best
}

fn try_align_oriented(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    (is_rc, min_votes, anchor): (bool, u16, Option<&MateAlignment>),
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<MateAlignment> {
    if scratch.v_hits.is_empty() && scratch.g_hits.is_empty() {
        return None;
    }
    let mut tr = BestMateTracker::default();
    let (v_cands, n_v) = top_virtual_diagonals(&scratch.v_hits);
    for &(wid, d1, d2, ar) in &v_cands[..n_v] {
        if let Some(mut c) = verify_virtual_candidate(index, read, (wid, d1, d2, ar, is_rc), cfg) {
            price_shift(index, read, &mut c);
            observe_mate_cand(&mut tr, c, anchor, cfg);
        }
    }
    let (g_cands, n_g) = top_genomic_diagonals(&scratch.g_hits, is_rc);
    let top_votes = g_cands[0].1;
    let mut strong_multi_seed = min_votes > 1
        || tr
            .best
            .is_some_and(|b| b.junc_cnt > 0 && b.edit_distance <= 2 && b.soft_clipped == 0);
    for &(gc, votes) in &g_cands[..n_g] {
        if votes < min_votes || (strong_multi_seed && votes <= 1 && votes < top_votes) {
            break;
        }
        if !is_redundant_exon_diag(tr.best.as_ref(), &gc)
            && let Some(mut cand) = verify_genomic_candidate(index, read, gc, cfg)
        {
            price_shift(index, read, &mut cand);
            strong_multi_seed |= is_strong_genomic_cand(&cand, votes, read.len);
            observe_mate_cand(&mut tr, cand, anchor, cfg);
        }
    }
    if !strong_multi_seed
        && should_try_denovo_split(tr.best.as_ref(), &scratch.g_hits)
        && let Some(c) = rescue_denovo_split_read(index, read, is_rc, &mut scratch.g_hits, cfg)
    {
        observe_mate_cand(&mut tr, c, anchor, cfg);
    }
    tr.best
}

#[inline]
fn should_try_denovo_split(best: Option<&MateAlignment>, g_hits: &[(u8, u16, u32)]) -> bool {
    let Some(b) = best else {
        return g_hits.len() >= 2;
    };
    let (r_s, r_e) = (usize::from(b.r_start), usize::from(b.r_end));
    g_hits.len() >= 2
        && b.edit_distance >= 3
        && (b.core_edits > 0
            || g_hits
                .iter()
                .any(|&(_, rp, _)| usize::from(rp) + 10 < r_s || usize::from(rp) + 11 > r_e))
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
    let n_pri = view.primary.len();
    for sm in &scratch.syncmers {
        let pq = ProbeQuery::new(sm.canonical_hash, 0, true);
        crate::index_simd::prefetch_bucket(&view.primary[pq.bucket_index(n_pri)]);
    }
    for (sm_idx, sm) in scratch.syncmers.iter().enumerate() {
        scratch.raw_hits.clear();
        let q = ProbeQuery::new(sm.canonical_hash, 0, true);
        let _ = probe_query_into(view, &q, MAX_SEED_OCCURRENCES, &mut scratch.raw_hits);
        if is_excessive_genomic_repeat(&scratch.raw_hits, MAX_SEED_OCCURRENCES) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{aligner::*, seq::mix64};

    #[test]
    fn opp_hits_and_top_diagonals_invariants() {
        let seq: Vec<u8> = (0..1_200u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x1234_5678) & 3) as usize])
            .collect();
        let ctg = IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        };
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 350), (600, 900)],
        };
        let (ctgs, txs) = (core::slice::from_ref(&ctg), core::slice::from_ref(&tx));
        let idx = VariantSplicedIndex::build(ctgs, &[], txs);
        let (mut s1, mut s2) = (AlignScratch::default(), AlignScratch::default());
        let junc = [&seq[260..350], &seq[600..610]].concat();
        for raw in [&seq[120..220], &junc[..], &seq[620..720]] {
            let r = PackedRead2Bit::from_ascii(raw, &[b'I'; 100]);
            for (a, b) in [(&r, &r.revcomp()), (&r.revcomp(), &r)] {
                collect_seed_hits(&idx, a, &mut s1);
                populate_opp_seed_hits(&idx, b.len, &mut s1);
                collect_seed_hits(&idx, b, &mut s2);
                assert_eq!((&s1.v_hits, &s1.g_hits), (&s2.v_hits, &s2.g_hits));
            }
        }
        let mut g: Vec<_> = (0..40u32).map(|i| (0, 0, 1_000 + i * 100)).collect();
        g.extend([(0, 10, 50_010), (0, 60, 50_060)]);
        let (g_top, n_g) = top_genomic_diagonals(&g, false);
        assert_eq!((n_g, g_top[0].0.diag1, g_top[0].1), (6, 50_000, 2));
        let mut v: Vec<_> = (0..40i32).map(|i| (0, i * 30, 0)).collect();
        v.extend([(7, 120, 10), (7, 120, 50)]);
        assert_eq!(top_virtual_diagonals(&v).0[0], (7, 120, 120, 10));
    }
}
