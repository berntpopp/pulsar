//! Multi-threaded RY-binned zero-allocation execution engine for [`VariantSplicedIndex`].

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::VariantSplicedIndex;
use crate::aligner_denovo::{
    rescue_denovo_split_read, rescue_mate_near_anchor, tag_mate_haplotype,
};
use crate::aligner_overhang_scan::{far_rescue, mate_partner_bound};
use crate::aligner_rescue::is_adapter_3p_at;
use crate::aligner_site_pair::price_shift;
use crate::aligner_verify::{
    BestMateTracker, GenomicCand, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, cmp_mate_quality,
    is_redundant_exon_diag, is_strong_genomic_cand, observe_mate_cand, top_genomic_diagonals,
    top_virtual_diagonals, verify_genomic_candidate, verify_virtual_candidate,
};
use crate::binning::{BinningConfig, BucketWorkUnit, sort_into_work_units};
use crate::index::PulsarHashRecord;
use crate::junction_learn::supports_junction;
use crate::qc::FragmentReads;
use crate::quant::{AssignedLocus, GeneFragmentCounts, GeneQuantIndex, GeneQuantRecord};
use crate::quant_diff::finalize_vcf_variant_calls;
pub use crate::quant_diff::{CalledVariant, VariantClassification};
use crate::quant_vcf_ase::{AseCounts, MergedFragment, packed_reads};
use crate::realign::RealignTier;
use crate::seq::{
    BucketSortKey, PackedRead2Bit, SYNCMER_K, Syncmer2Bit, extract_fragment_sort_key,
};
use crate::short_vcf::ShortVcfRecord;
mod seed_hits;
use crate::splicing::{
    AlignedSpan, CandidateJunction, Fraser2JaccardRow, HaplotypeTag, OutriggerEventSummary,
    PackedJunctionKey, ReducedSpliceTensor, SpliceStrand, SpliceTensorConfig, SpliceTensorShard,
    compute_fraser2_jaccard_with_keys, extract_outrigger_se_mxe, reduce_splice_shards,
};
use seed_hits::{collect_seed_hits, populate_opp_seed_hits};

/// Maximum seed occurrences retained per syncmer probe before high-copy repeat filtering.
pub const MAX_SEED_OCCURRENCES: usize = 32;
const DISCORDANT_PAIR_PENALTY: u16 = 12;
const STREAM_MERGE_PARTS: u64 = 64; // streaming splice accumulator key partitions, merged in parallel

pub use crate::config::AlignConfig;

/// Mapped coordinate summary for a single paired-end fragment (`0`-based half-open `[start, end)`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentLocus {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub edit_distance: u8,
    pub is_spliced: bool,
    /// Transcript strand under `--library-strand forward|reverse` (`Unknown` when unstranded); sits
    /// in former padding, the struct stays 12 bytes.
    #[serde(default)]
    pub strand: SpliceStrand,
}
const _: () = assert!(size_of::<FragmentLocus>() == 12);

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
    /// A seed was dropped as a > `MAX_SEED_OCCURRENCES`-copy repeat: the candidate loci may miss
    /// the read's source copy.
    repeat_capped: bool,
}

#[derive(Debug, Default)]
struct BatchCounters {
    mapped: usize,
    spliced: usize,
    tier0_hits: usize,
    alt_phased: usize,
    ase: AseCounts,
}

impl BatchCounters {
    fn merge_from(&mut self, other: Self) {
        self.mapped += other.mapped;
        self.spliced += other.spliced;
        self.tier0_hits += other.tier0_hits;
        self.alt_phased += other.alt_phased;
        self.ase.merge(other.ase);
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
    Option<(GeneQuantIndex, GeneFragmentCounts)>, // folds `loci` per chunk instead of buffering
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
            None,
        )
    }

    /// As [`Self::new`], but fold gene counts per chunk instead of buffering one locus per pair.
    #[must_use]
    pub fn with_gene_quant(cfg: &AlignConfig, mut quant: GeneQuantIndex) -> Self {
        quant.ase_overlap_all = cfg.ase_overlap_all;
        quant.drop_ambiguous = cfg.count_drop_ambiguous;
        let mut st = Self::new(cfg);
        st.3 = Some((quant, GeneFragmentCounts::default()));
        st
    }

    /// Align `pairs` in parallel and record fragment observations into the streaming summary state.
    pub fn align_and_record_chunk(
        &mut self,
        index: &VariantSplicedIndex,
        pairs: &[(PackedRead2Bit, PackedRead2Bit)],
        cfg: &AlignConfig,
        out_mates: &mut Vec<(Option<MateAlignment>, Option<MateAlignment>)>,
    ) {
        Self::align_chunk(index, pairs, cfg, out_mates);
        self.record_mates(index, out_mates, cfg, |i| packed_reads(&pairs[i]));
    }

    /// Align `pairs` in parallel into `out_mates` without recording (e.g. a two-pass learning pass).
    pub fn align_chunk(
        index: &VariantSplicedIndex,
        pairs: &[(PackedRead2Bit, PackedRead2Bit)],
        cfg: &AlignConfig,
        out_mates: &mut Vec<(Option<MateAlignment>, Option<MateAlignment>)>,
    ) {
        let map_pair = |s: &mut _, (r1, r2): &_| align_fragment_pair(index, r1, r2, cfg, s);
        let mates = pairs.par_iter().map_init(AlignScratch::default, map_pair);
        mates.collect_into_vec(out_mates);
    }

    /// Record already-aligned fragment `mates` (e.g. tiled `> 192 bp` reads) into the streaming
    /// summary state; `reads(i)` are the reads of `mates[i]` (their bases at `--vcf` het SNPs).
    pub fn record_mates<'a>(
        &mut self,
        index: &VariantSplicedIndex,
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        cfg: &AlignConfig,
        reads: impl Fn(usize) -> FragmentReads<'a> + Sync,
    ) {
        let min_anchor = cfg.min_splice_anchor;
        let quant = self.3.as_ref().map(|(q, _)| q);
        let ctx = (index, quant, cfg);
        let sub_outs: Vec<_> = mates
            .par_chunks(1_024)
            .enumerate()
            .map(|(k, chunk)| {
                let mut shard = SpliceTensorShard::new(SpliceTensorConfig { min_anchor });
                let mut counts = BatchCounters::default();
                let loci: Vec<Option<AssignedLocus>> = chunk
                    .iter()
                    .enumerate()
                    .map(|(i, (m1, m2))| {
                        let m = select_mates_to_merge(m1.as_ref(), m2.as_ref(), cfg)?;
                        let frag = (m, reads(k * 1_024 + i));
                        let loc = record_fragment_into_shard(ctx, &frag, &mut shard, &mut counts)?;
                        // `#368`: the merged mates' aligned blocks, not the span, pick the gene.
                        Some((loc, quant.and_then(|q| q.lookup_mates_gene(&loc, m))))
                    })
                    .collect();
                let buckets = shard.take_bucketed_junctions(STREAM_MERGE_PARTS);
                (shard, buckets, counts, loci)
            })
            .collect();
        // Integer sums over disjoint key partitions: same totals as one serial merge, in parallel.
        self.0.par_iter_mut().enumerate().for_each(|(part, acc)| {
            for (shard, buckets, _, _) in &sub_outs {
                acc.merge_part_bucket(shard, &buckets[part], (part as u64, STREAM_MERGE_PARTS));
            }
        });
        for (_, _, counts, sub_loci) in sub_outs {
            self.1.merge_from(counts);
            match &mut self.3 {
                Some((quant, acc)) => quant.fold_assigned(acc, sub_loci), // no loci buffered
                None => (self.2).extend(sub_loci.into_iter().map(|f| f.map(|(loc, _)| loc))),
            }
        }
    }

    /// Finalize inline `FRASER 2.0` / `Outrigger` splicing and `VCF` genotyping summaries.
    #[must_use]
    pub fn finish(self, index: &VariantSplicedIndex, cfg: &AlignConfig) -> AlignBatchSummary {
        self.finish_with_gene_quant(index, cfg, &[]).0
    }

    /// [`Self::finish`] plus the gene records of [`Self::with_gene_quant`] (empty without it);
    /// `genotyped` het SNV calls join gene ASE as unphased sites (`align.ase_from_calls`, `#370`).
    #[must_use]
    pub fn finish_with_gene_quant(
        self,
        index: &VariantSplicedIndex,
        cfg: &AlignConfig,
        genotyped: &[ShortVcfRecord],
    ) -> (AlignBatchSummary, Vec<GeneQuantRecord>) {
        let Self(shards, mut counters, loci, quant) = self;
        let gene_ase = std::mem::take(&mut counters.ase.genes);
        let mut workers: Vec<WorkerOut> = (shards.into_iter())
            .map(|s| (s, BatchCounters::default(), Vec::new()))
            .collect();
        if let Some(first) = workers.first_mut() {
            first.1 = counters;
        }
        let mut summary = finalize_batch_summary(index, loci, workers, cfg);
        let recs = quant.map_or_else(Vec::new, |(quant, mut counts)| {
            counts.ase = gene_ase;
            summary.total_fragments = counts.fragments;
            (summary.variant_calls).extend(quant.ase_calls_from_genotyper(index, genotyped));
            quant.quantify_counts(counts, &summary)
        });
        (summary, recs)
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
    let binned = sort_into_work_units(keys, BinningConfig::default());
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
        snp_maps.push(counts.ase.sites);
        for (fid, loc) in loci {
            if let Some(slot) = out.loci.get_mut(fid) {
                *slot = Some(loc);
            }
        }
        shards.push(shard);
    }
    let tensor = reduce_splice_shards(shards);
    (out.jaccard_rows, out.outrigger_events) = rayon::join(
        || {
            let keys = annotated_intron_keys(index, &tensor);
            compute_fraser2_jaccard_with_keys(&tensor, cfg.jaccard_pseudocount, &keys, 1)
        },
        || extract_outrigger_se_mxe(&tensor, 5_000),
    );
    out.variant_calls = finalize_vcf_variant_calls(&index.chroms, snp_maps);
    out
}

/// GTF introns with no split row in `tensor` under any strand label: zero-split retention
/// candidates (`#359`). `annotated_donors` is the sorted `(donor, acceptor, strand)` intron set.
fn annotated_intron_keys(
    index: &VariantSplicedIndex,
    tensor: &ReducedSpliceTensor,
) -> Vec<PackedJunctionKey> {
    let split_any_strand = |k: PackedJunctionKey| {
        (0..4).any(|s| {
            tensor
                .junctions
                .contains_key(&PackedJunctionKey(k.0 & !3 | s))
        })
    };
    (index.chroms.iter().enumerate())
        .flat_map(|(cid, chr)| {
            let cid = u8::try_from(cid).ok();
            (chr.annotated_donors.iter())
                .filter_map(move |&(d, a, st)| PackedJunctionKey::new(cid?, d, a, st))
        })
        .filter(|&k| !split_any_strand(k))
        .collect()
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
                && let Some(loc) = record_fragment_into_shard(
                    (index, None, cfg),
                    &(mates, packed_reads(&(r1, r2))),
                    &mut shard,
                    &mut counts,
                )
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
    // Far-site pairing per mate, also when it is rescued next to the other one (`pair_sites`).
    let p1 = (r1, !scratch.repeat_capped);
    let mut m2 = align_single_mate(index, r2, m1.as_ref(), cfg, scratch);
    let p2 = (r2, !scratch.repeat_capped);

    match (m1, m2) {
        (Some(a), None) => m2 = rescue_mate_near_anchor(index, &a, p2, cfg),
        (None, Some(b)) => m1 = rescue_mate_near_anchor(index, &b, p1, cfg),
        (Some(a), Some(b)) if !is_concordant_pair(&a, &b, cfg) => {
            resolve_discordant_mates(index, (p1, p2), (&mut m1, &mut m2), &(a, b), cfg);
        }
        (Some(a), Some(b)) => {
            if let Some(r1_res) = try_reanchor_mate(index, &b, p1, &a, cfg) {
                m1 = Some(r1_res);
            } else if let Some(r2_res) = try_reanchor_mate(index, &a, p2, &b, cfg) {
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
        // Unique mate + >3kb concordant span cannot be a paralog (#393); preserve NH=1.
        let far_unique = (a.nh == 1 || b.nh == 1) && a.start_pos().abs_diff(b.start_pos()) > 3_072;
        let nh = if far_unique { 1 } else { a.nh.max(b.nh).max(1) };
        (a.nh, b.nh) = (nh, nh);
    }
    (m1, m2)
}

fn try_reanchor_mate(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_read: (&PackedRead2Bit, bool),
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
    (r1, r2): ((&PackedRead2Bit, bool), (&PackedRead2Bit, bool)),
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
    (index, quant, cfg): (&VariantSplicedIndex, Option<&GeneQuantIndex>, &AlignConfig),
    (mates, reads): &MergedFragment<'_, '_>,
    shard: &mut SpliceTensorShard,
    stats: &mut BatchCounters,
) -> Option<FragmentLocus> {
    let mut spans = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS * 2];
    let mut juncs = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS * 2];
    let (mut s_cnt, mut j_cnt) = (0usize, 0usize);
    let (mut best_ed, mut chrom_id) = (u8::MAX, 0u8);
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
        best_ed = best_ed.min(mate.edit_distance);
    }
    if s_cnt == 0 {
        return None;
    }
    let start = spans[..s_cnt].iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans[..s_cnt].iter().map(|s| s.end).max().unwrap_or(start);
    let hap = stats.ase.observe((index, quant), *mates, reads);
    stats.mapped += 1;
    stats.spliced += usize::from(j_cnt > 0);
    stats.alt_phased += usize::from(hap == HaplotypeTag::AltH1);
    shard.observe_raw(chrom_id, hap, &spans[..s_cnt], &juncs[..j_cnt]);
    // `--count-multimappers unique` (#368): an `NH > 1` fragment keeps its splice/ASE evidence and
    // stats but gets no locus, so `--out-counts` (and the mean fragment length) skip it.
    if cfg.count_unique_only && [mates.0, mates.1].into_iter().flatten().any(|m| m.nh > 1) {
        return None;
    }
    // `mates` is positional `(read1, read2)`; a lone read 2 of an FR pair has read 1 opposite it.
    let read1_rc = mates
        .0
        .map_or(mates.1.is_some_and(|m2| !m2.is_rc), |m1| m1.is_rc);
    Some(FragmentLocus {
        chrom_id,
        start,
        end,
        edit_distance: best_ed,
        is_spliced: j_cnt > 0,
        strand: cfg.library_strand.transcript_strand(read1_rc),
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
    scratch.repeat_capped = false;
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
        let gc = GenomicCand {
            pair_sites: !scratch.repeat_capped,
            partner_bound: mate_partner_bound(anchor, &gc, read.len, cfg),
            ..gc
        };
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
    far_rescue(index, (read, !scratch.repeat_capped), tr, anchor, cfg)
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

#[cfg(test)]
mod tests {
    mod stream_blocks;
    mod stream_quant;
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};
    use crate::splicing::JunctionAcc;

    #[test]
    fn annotated_intron_already_split_under_another_strand_label_is_not_a_candidate() {
        let ctg = [IndexContig {
            name: "c1".into(),
            seq: vec![b'A'; 4_000],
        }];
        let exons = |a: u32| vec![(1_000, 1_200), (a, a + 300)];
        let txs = [1_600, 2_600].map(|a| IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Reverse,
            exons: exons(a),
        });
        let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
        let key = |a, st| PackedJunctionKey::new(0, 1_200, a, st);
        let mut tensor = ReducedSpliceTensor::default();
        let split = JunctionAcc {
            split: 3,
            ..JunctionAcc::default()
        };
        tensor
            .junctions
            .extend(key(1_600, SpliceStrand::NonCanonical).map(|k| (k, split)));
        let want: Vec<_> = key(2_600, SpliceStrand::Reverse).into_iter().collect();
        assert_eq!(annotated_intron_keys(&idx, &tensor), want);
    }
}
