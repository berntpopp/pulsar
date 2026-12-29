//! Inline `Megadepth` / `mosdepth` differential prefix-sum coverage engine (`PMC8628444 #Sec30`).
//!
//! Computes exact CIGAR-aware per-base coverage (`BedGraph`), Area Under Coverage (`AUC`), and
//! `recount3` disjoint exonic base-pair coverage sums across `all` mapped reads and `MAPQ >= 10`
//! reads in $O(B \log B + E)$ time without materializing aBAM file or dense whole-genome array.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner_verify::{MAX_MATE_SPANS, MateAlignment};
pub use crate::coverage_regions::{
    DogReadthroughRecord, IntronRetentionRecord, RegionCoverageRecord, format_region_coverage_tsv,
    subtract_sorted_intervals,
};
use crate::coverage_regions::{
    accumulate_subinterval_overlaps, build_chrom_region_targets, finalize_region_records,
};
use crate::pos_sums::merge_sorted_into;
use crate::quant::QuantTranscript;
use crate::splicing::SpliceStrand;

const Q10_BIT: u64 = 1u64 << 31;
const END_MASK: u64 = 0x7FFF_FFFF;

/// Disjoint exonic interval (`0`-based half-open `[start, end)`) for `recount3` / `Megadepth` quantification.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DisjointExonInterval {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
}

/// Per-exon base-coverage sum (`AUC`) and mean depth for `all` and `MAPQ >= 10` reads (`Megadepth` `#Sec30`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DisjointExonCoverage {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
    pub base_sum_all: u64,
    pub base_sum_q10: u64,
    pub mean_depth_all: f64,
    pub mean_depth_q10: f64,
}

/// Complete whole-genome `Megadepth` coverage summary (`AUC` and disjoint exon base sums).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CoverageSummary {
    pub auc_all: u64,
    pub auc_q10: u64,
    pub exonic_auc_all: u64,
    pub exonic_auc_q10: u64,
    pub chrom_auc_all: Vec<u64>,
    pub chrom_auc_q10: Vec<u64>,
    pub exon_coverage: Vec<DisjointExonCoverage>,
    pub intron_retention: Vec<IntronRetentionRecord>,
    pub dog_readthrough: Vec<DogReadthroughRecord>,
}

/// Streaming per-chromosome coverage: packed 8-byte exon spans, periodically folded into sorted
/// per-position depth deltas so memory is bounded by distinct span boundaries, not read count.
#[derive(Debug, Clone, Default)]
pub struct CoverageAccumulator {
    chrom_spans: Vec<Vec<u64>>,
    chrom_deltas: Vec<Vec<(u32, i32, i32)>>,
    compact_at: usize,
}

type GeneExonMap = BTreeMap<(u8, String), (String, SpliceStrand, Vec<(u32, u32)>)>;

/// Build sorted per-gene disjoint exonic intervals (`recount3` `#Sec16`) from annotated transcripts.
#[must_use]
pub fn build_disjoint_exons(
    num_chroms: usize,
    transcripts: &[QuantTranscript],
) -> Vec<DisjointExonInterval> {
    let mut grouped = GeneExonMap::new();
    for tx in transcripts {
        if usize::from(tx.chrom_id) < num_chroms && !tx.exons.is_empty() {
            let entry = grouped
                .entry((tx.chrom_id, tx.gene_id.clone()))
                .or_insert_with(|| (tx.gene_name.clone(), tx.strand, Vec::new()));
            entry
                .2
                .extend(tx.exons.iter().copied().filter(|&(s, e)| s < e));
        }
    }
    let grouped_vec: Vec<_> = grouped.into_iter().collect();
    let mut out: Vec<DisjointExonInterval> = grouped_vec
        .into_par_iter()
        .flat_map_iter(|((chrom_id, gene_id), (gene_name, strand, raw_exons))| {
            split_into_disjoint_segments(&raw_exons)
                .into_iter()
                .map(move |(start, end)| DisjointExonInterval {
                    chrom_id,
                    start,
                    end,
                    strand,
                    gene_id: gene_id.clone(),
                    gene_name: gene_name.clone(),
                })
        })
        .collect();
    out.par_sort_unstable_by(|a, b| {
        (a.chrom_id, a.start, a.end, &a.gene_id).cmp(&(b.chrom_id, b.start, b.end, &b.gene_id))
    });
    out
}

fn split_into_disjoint_segments(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut events = Vec::with_capacity(exons.len() * 2);
    for &(s, e) in exons {
        if s < e {
            events.push((s, 1i32));
            events.push((e, -1i32));
        }
    }
    events.sort_unstable_by_key(|&(pos, _)| pos);
    let mut out = Vec::with_capacity(events.len());
    let (mut depth, mut prev, mut i) = (0i32, 0u32, 0usize);
    while i < events.len() {
        let pos = events[i].0;
        if depth > 0 && prev < pos {
            out.push((prev, pos));
        }
        while i < events.len() && events[i].0 == pos {
            depth += events[i].1;
            i += 1;
        }
        prev = pos;
    }
    out
}

impl CoverageAccumulator {
    /// Initialize a streaming coverage accumulator for `num_chroms` reference contigs.
    #[must_use]
    pub fn new(num_chroms: usize) -> Self {
        Self {
            chrom_spans: vec![Vec::new(); num_chroms],
            chrom_deltas: vec![Vec::new(); num_chroms],
            compact_at: 1 << 18,
        }
    }

    /// Record all aligned CIGAR exonic spans from a chunk of mate alignments.
    pub fn record_mates(&mut self, mates: &[(Option<MateAlignment>, Option<MateAlignment>)]) {
        for (m1, m2) in mates {
            if let (Some(a), Some(b)) = (m1.as_ref(), m2.as_ref())
                && a.chrom_id == b.chrom_id
                && a.is_rc != b.is_rc
                && a.start_pos() < b.end_pos()
                && b.start_pos() < a.end_pos()
            {
                let (pri, sec) = if a.mapq() >= b.mapq() { (a, b) } else { (b, a) };
                if let Some(bucket) = self.chrom_spans.get_mut(usize::from(pri.chrom_id)) {
                    push_overlapping_pair(bucket, pri, sec);
                }
                self.compact_if_full(usize::from(pri.chrom_id));
                continue;
            }
            for mate in [m1.as_ref(), m2.as_ref()].into_iter().flatten() {
                if let Some(bucket) = self.chrom_spans.get_mut(usize::from(mate.chrom_id)) {
                    push_mate_spans(bucket, mate, &[]);
                }
                self.compact_if_full(usize::from(mate.chrom_id));
            }
        }
    }

    /// Fold a chromosome's pending spans once they reach a quarter of its deltas (`O(1)` amortized merge).
    fn compact_if_full(&mut self, cid: usize) {
        if let (Some(spans), Some(deltas)) = (
            self.chrom_spans.get_mut(cid),
            self.chrom_deltas.get_mut(cid),
        ) && spans.len() >= self.compact_at.max(deltas.len() >> 2)
        {
            compact_deltas(deltas, spans);
        }
    }

    /// Hand the coverage of all contigs to `sink` as 4-column UCSC `BedGraph` text
    /// (`chrom\tstart\tend\tdepth`), in pieces of about 1 MB. A row is a run of constant depth, both
    /// over all reads (the printed one) and over `MAPQ >= 10` reads.
    ///
    /// # Errors
    /// Returns the first error of `sink`.
    pub fn write_bedgraph<E>(
        &mut self,
        chrom_names: &[&str],
        mut sink: impl FnMut(&str) -> Result<(), E>,
    ) -> Result<(), E> {
        const PIECE: usize = 1 << 20;
        (self.chrom_deltas.par_iter_mut())
            .zip(&mut self.chrom_spans)
            .for_each(|(deltas, spans)| {
                compact_deltas(deltas, spans);
                *spans = Vec::new();
            });
        let mut text = String::with_capacity(PIECE + 256);
        for (deltas, chr) in self.chrom_deltas.iter().zip(chrom_names) {
            let (mut depth, mut run) = ((0i32, 0i32), None);
            for &(pos, d_all, d_q10) in deltas {
                let next = (depth.0 + d_all, depth.1 + d_q10);
                if next == depth {
                    continue;
                }
                if let Some(start) = run.filter(|_| depth.0 > 0) {
                    let _ = writeln!(text, "{chr}\t{start}\t{pos}\t{}", depth.0);
                    if text.len() >= PIECE {
                        sink(&text)?;
                        text.clear();
                    }
                }
                (depth, run) = (next, Some(pos));
            }
        }
        sink(&text)
    }

    /// Sweep all chromosomes in parallel to produce `AUC` and disjoint-exon sums. `contig_lens` (bp,
    /// by contig id) bound the read-through windows.
    #[must_use]
    pub fn finish(
        self,
        disjoint_exons: &[DisjointExonInterval],
        contig_lens: &[usize],
    ) -> CoverageSummary {
        let num_chroms = self.chrom_spans.len();
        let mut exons_by_chrom: Vec<Vec<&DisjointExonInterval>> = vec![Vec::new(); num_chroms];
        for ex in disjoint_exons {
            if let Some(slot) = exons_by_chrom.get_mut(usize::from(ex.chrom_id)) {
                slot.push(ex);
            }
        }
        let contig_lens: Vec<u32> = (0..num_chroms)
            .map(|c| contig_lens.get(c).and_then(|&l| u32::try_from(l).ok()))
            .map(|len| len.unwrap_or(u32::MAX))
            .collect();
        let per_chrom: Vec<ChromSweepOut> = self
            .chrom_spans
            .into_par_iter()
            .zip(self.chrom_deltas)
            .zip(exons_by_chrom)
            .enumerate()
            .map(|(cid, ((mut spans, mut deltas), exons))| {
                compact_deltas(&mut deltas, &mut spans);
                drop(spans);
                #[expect(clippy::cast_possible_truncation, reason = "cid < 255")]
                sweep_chrom_coverage(cid as u8, &deltas, &exons, contig_lens[cid])
            })
            .collect();
        let mut summary = CoverageSummary {
            chrom_auc_all: Vec::with_capacity(num_chroms),
            chrom_auc_q10: Vec::with_capacity(num_chroms),
            ..CoverageSummary::default()
        };
        for c in per_chrom {
            summary.auc_all += c.auc_all;
            summary.auc_q10 += c.auc_q10;
            summary.exonic_auc_all += c.exonic_auc_all;
            summary.exonic_auc_q10 += c.exonic_auc_q10;
            summary.chrom_auc_all.push(c.auc_all);
            summary.chrom_auc_q10.push(c.auc_q10);
            summary.exon_coverage.extend(c.exon_cov);
            summary.intron_retention.extend(c.intron_retention);
            summary.dog_readthrough.extend(c.dog_readthrough);
        }
        summary
    }
}

#[derive(Default)]
struct ChromSweepOut {
    auc_all: u64,
    auc_q10: u64,
    exonic_auc_all: u64,
    exonic_auc_q10: u64,
    exon_cov: Vec<DisjointExonCoverage>,
    intron_retention: Vec<IntronRetentionRecord>,
    dog_readthrough: Vec<DogReadthroughRecord>,
}

fn push_overlapping_pair(bucket: &mut Vec<u64>, pri: &MateAlignment, sec: &MateAlignment) {
    push_mate_spans(bucket, pri, &[]);
    let mut cuts = [(0u32, 0u32); MAX_MATE_SPANS];
    let mut n_cuts = 0usize;
    for sp in pri.spans_slice() {
        if sp.start < sp.end && n_cuts < cuts.len() {
            cuts[n_cuts] = (sp.start, sp.end);
            n_cuts += 1;
        }
    }
    push_mate_spans(bucket, sec, &cuts[..n_cuts]);
}

fn push_mate_spans(bucket: &mut Vec<u64>, mate: &MateAlignment, cuts: &[(u32, u32)]) {
    let q10 = if mate.mapq() >= 10 { Q10_BIT } else { 0 };
    for sp in mate.spans_slice() {
        if sp.start >= sp.end {
            continue;
        }
        if cuts.is_empty() {
            let len = u64::from(sp.end - sp.start) & END_MASK;
            bucket.push((u64::from(sp.start) << 32) | len | q10);
        } else {
            for (s, e) in subtract_sorted_intervals((sp.start, sp.end), cuts) {
                let len = u64::from(e - s) & END_MASK;
                bucket.push((u64::from(s) << 32) | len | q10);
            }
        }
    }
}

/// Drain packed spans into `deltas`, keeping it sorted with one summed entry per boundary position.
/// Zero-net positions are kept, so any compaction schedule yields the exact one-shot delta list.
fn compact_deltas(deltas: &mut Vec<(u32, i32, i32)>, spans: &mut Vec<u64>) {
    let mut add = Vec::with_capacity(spans.len() * 2);
    for p in spans.drain(..) {
        let start = u32::try_from(p >> 32).unwrap_or(0);
        let end = start.saturating_add(u32::try_from(p & END_MASK).unwrap_or(0));
        let q10 = i32::from((p & Q10_BIT) != 0);
        add.push((start, 1, q10));
        add.push((end, -1, -q10));
    }
    add.sort_unstable_by_key(|&(pos, _, _)| pos);
    merge_sorted_into(deltas, &add, |e| e.0);
    deltas.dedup_by(|cur, last| {
        let same = cur.0 == last.0;
        if same {
            last.1 += cur.1;
            last.2 += cur.2;
        }
        same
    });
}

fn sweep_chrom_coverage(
    chrom_id: u8,
    deltas: &[(u32, i32, i32)],
    exons: &[&DisjointExonInterval],
    contig_len: u32,
) -> ChromSweepOut {
    let (reg_targets, reg_pieces) = build_chrom_region_targets(exons, contig_len);
    let mut exon_sums: Vec<(u64, u64)> = vec![(0, 0); exons.len()];
    let mut reg_sums: Vec<(u64, u64)> = vec![(0, 0); reg_targets.len()];
    let mut out = ChromSweepOut::default();
    let (mut cur_all, mut cur_q10) = (0i32, 0i32);
    let (mut ex_cursor, mut reg_cursor, mut reg_active) = (0usize, 0usize, Vec::new());
    for w in deltas.windows(2) {
        cur_all += w[0].1;
        cur_q10 += w[0].2;
        let (seg_s, seg_e) = (w[0].0, w[1].0);
        if cur_all <= 0 || seg_s >= seg_e {
            continue;
        }
        let val_all = u32::try_from(cur_all).unwrap_or(0);
        let val_q10 = u32::try_from(cur_q10.max(0)).unwrap_or(0);
        let len = u64::from(seg_e - seg_s);
        out.auc_all += len * u64::from(val_all);
        out.auc_q10 += len * u64::from(val_q10);
        accumulate_exon_overlaps(
            exons,
            &mut exon_sums,
            &mut ex_cursor,
            ((seg_s, seg_e), (val_all, val_q10)),
            (&mut out.exonic_auc_all, &mut out.exonic_auc_q10),
        );
        accumulate_subinterval_overlaps(
            &reg_pieces,
            &mut reg_sums,
            (&mut reg_cursor, &mut reg_active),
            (seg_s, seg_e),
            (val_all, val_q10),
        );
    }
    out.exon_cov = finalize_exon_coverage(exons, &exon_sums);
    (out.intron_retention, out.dog_readthrough) =
        finalize_region_records(chrom_id, reg_targets, &reg_sums);
    out
}

fn accumulate_exon_overlaps(
    exons: &[&DisjointExonInterval],
    exon_sums: &mut [(u64, u64)],
    ex_cursor: &mut usize,
    ((seg_s, seg_e), (val_all, val_q10)): ((u32, u32), (u32, u32)),
    (ex_auc_all, ex_auc_q10): (&mut u64, &mut u64),
) {
    while *ex_cursor < exons.len() && exons[*ex_cursor].end <= seg_s {
        *ex_cursor += 1;
    }
    let mut idx = *ex_cursor;
    let mut max_cov_end = seg_s;
    while idx < exons.len() && exons[idx].start < seg_e {
        let ov_s = seg_s.max(exons[idx].start);
        let ov_e = seg_e.min(exons[idx].end);
        if ov_s < ov_e {
            let bp = u64::from(ov_e - ov_s);
            exon_sums[idx].0 += bp * u64::from(val_all);
            exon_sums[idx].1 += bp * u64::from(val_q10);
            let union_s = ov_s.max(max_cov_end);
            if union_s < ov_e {
                let ubp = u64::from(ov_e - union_s);
                *ex_auc_all += ubp * u64::from(val_all);
                *ex_auc_q10 += ubp * u64::from(val_q10);
                max_cov_end = ov_e;
            }
        }
        idx += 1;
    }
}

fn finalize_exon_coverage(
    exons: &[&DisjointExonInterval],
    exon_sums: &[(u64, u64)],
) -> Vec<DisjointExonCoverage> {
    exons
        .iter()
        .zip(exon_sums)
        .map(|(ex, &(sum_all, sum_q10))| {
            let len = f64::from((ex.end - ex.start).max(1));
            #[expect(clippy::cast_precision_loss, reason = "exon base sum fits in f64")]
            let (mean_depth_all, mean_depth_q10) = (sum_all as f64 / len, sum_q10 as f64 / len);
            DisjointExonCoverage {
                chrom_id: ex.chrom_id,
                start: ex.start,
                end: ex.end,
                strand: ex.strand,
                gene_id: ex.gene_id.clone(),
                gene_name: ex.gene_name.clone(),
                base_sum_all: sum_all,
                base_sum_q10: sum_q10,
                mean_depth_all,
                mean_depth_q10,
            }
        })
        .collect()
}

/// Format `recount3` / `Megadepth` disjoint exon base-coverage sums as TSV.
#[must_use]
pub fn format_disjoint_exon_tsv(records: &[DisjointExonCoverage], chrom_names: &[&str]) -> String {
    let mut out = String::from(
        "chrom\tstart\tend\tstrand\tgene_id\tgene_name\tlength\tbase_sum_all\tbase_sum_q10\tmean_depth_all\tmean_depth_q10\n",
    );
    for r in records {
        let chr = chrom_names
            .get(usize::from(r.chrom_id))
            .copied()
            .unwrap_or("*");
        let strand = match r.strand {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let len = r.end.saturating_sub(r.start);
        let _ = writeln!(
            out,
            "{chr}\t{}\t{}\t{strand}\t{}\t{}\t{len}\t{}\t{}\t{:.4}\t{:.4}",
            r.start,
            r.end,
            r.gene_id,
            r.gene_name,
            r.base_sum_all,
            r.base_sum_q10,
            r.mean_depth_all,
            r.mean_depth_q10,
        );
    }
    out
}

#[cfg(test)]
#[path = "coverage_compact_tests.rs"]
mod compact_tests;

#[cfg(test)]
#[path = "coverage_tests.rs"]
mod tests;
