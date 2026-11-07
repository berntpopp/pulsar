//! Inline `Megadepth` / `mosdepth` differential prefix-sum coverage engine (`PMC8628444 #Sec30`).
//!
//! Computes exact CIGAR-aware per-base coverage (`BedGraph`), Area Under Coverage (`AUC`), and
//! `recount3` disjoint exonic base-pair coverage sums across `all` mapped reads and `MAPQ >= 10`
//! reads in $O(B \log B + E)$ time without materializing aBAM file or dense whole-genome array.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner_verify::MateAlignment;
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

/// Constant-depth `BedGraph` run (`0`-based half-open `[start, end)`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BedGraphInterval {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub depth_all: u32,
    pub depth_q10: u32,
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

/// Complete whole-genome `Megadepth` coverage summary (`AUC`, `BedGraph`, and disjoint exon base sums).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CoverageSummary {
    pub auc_all: u64,
    pub auc_q10: u64,
    pub exonic_auc_all: u64,
    pub exonic_auc_q10: u64,
    pub chrom_auc_all: Vec<u64>,
    pub chrom_auc_q10: Vec<u64>,
    pub bedgraph: Vec<BedGraphInterval>,
    pub exon_coverage: Vec<DisjointExonCoverage>,
}

/// Streaming accumulator of packed 8-byte aligned exon blocks per chromosome.
#[derive(Debug, Clone, Default)]
pub struct CoverageAccumulator {
    chrom_spans: Vec<Vec<u64>>,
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
    let mut out = Vec::new();
    for ((chrom_id, gene_id), (gene_name, strand, raw_exons)) in grouped {
        for (start, end) in split_into_disjoint_segments(&raw_exons) {
            out.push(DisjointExonInterval {
                chrom_id,
                start,
                end,
                strand,
                gene_id: gene_id.clone(),
                gene_name: gene_name.clone(),
            });
        }
    }
    out.sort_by(|a, b| {
        (a.chrom_id, a.start, a.end, &a.gene_id).cmp(&(b.chrom_id, b.start, b.end, &b.gene_id))
    });
    out
}

fn split_into_disjoint_segments(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut cuts = Vec::with_capacity(exons.len() * 2);
    for &(s, e) in exons {
        if s < e {
            cuts.push(s);
            cuts.push(e);
        }
    }
    cuts.sort_unstable();
    cuts.dedup();
    let mut out = Vec::with_capacity(cuts.len().saturating_sub(1));
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        if a < b && exons.iter().any(|&(s, e)| s <= a && b <= e) {
            out.push((a, b));
        }
    }
    out
}

impl CoverageAccumulator {
    /// Initialize a streaming coverage accumulator for `num_chroms` reference contigs.
    #[must_use]
    pub fn new(num_chroms: usize) -> Self {
        Self {
            chrom_spans: vec![Vec::new(); num_chroms],
        }
    }

    /// Record all aligned CIGAR exonic spans from a chunk of mate alignments.
    pub fn record_mates(&mut self, mates: &[(Option<MateAlignment>, Option<MateAlignment>)]) {
        for (m1, m2) in mates {
            for mate in [m1.as_ref(), m2.as_ref()].into_iter().flatten() {
                let Some(bucket) = self.chrom_spans.get_mut(usize::from(mate.chrom_id)) else {
                    continue;
                };
                let q10 = if mate.mapq() >= 10 { Q10_BIT } else { 0 };
                for sp in mate.spans_slice() {
                    if sp.start < sp.end {
                        let len = u64::from(sp.end - sp.start) & END_MASK;
                        let packed = (u64::from(sp.start) << 32) | len | q10;
                        bucket.push(packed);
                    }
                }
            }
        }
    }

    /// Sweep all chromosomes in parallel to produce `AUC`, optional `BedGraph`, and disjoint-exon sums.
    #[must_use]
    pub fn finish(
        self,
        disjoint_exons: &[DisjointExonInterval],
        emit_bedgraph: bool,
    ) -> CoverageSummary {
        let num_chroms = self.chrom_spans.len();
        let mut exons_by_chrom: Vec<Vec<&DisjointExonInterval>> = vec![Vec::new(); num_chroms];
        for ex in disjoint_exons {
            if let Some(slot) = exons_by_chrom.get_mut(usize::from(ex.chrom_id)) {
                slot.push(ex);
            }
        }
        let per_chrom: Vec<ChromSweepOut> = self
            .chrom_spans
            .into_par_iter()
            .zip(exons_by_chrom)
            .enumerate()
            .map(|(cid, (spans, exons))| {
                #[expect(clippy::cast_possible_truncation, reason = "cid < 255")]
                sweep_chrom_coverage(cid as u8, &spans, &exons, emit_bedgraph)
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
            summary.bedgraph.extend(c.bedgraph);
            summary.exon_coverage.extend(c.exon_cov);
        }
        summary
    }
}

struct ChromSweepOut {
    auc_all: u64,
    auc_q10: u64,
    exonic_auc_all: u64,
    exonic_auc_q10: u64,
    bedgraph: Vec<BedGraphInterval>,
    exon_cov: Vec<DisjointExonCoverage>,
}

fn build_sorted_boundary_deltas(spans: &[u64]) -> Vec<(u32, i32, i32)> {
    let mut raw: Vec<(u32, i32, i32)> = Vec::with_capacity(spans.len() * 2);
    for &p in spans {
        let start = u32::try_from(p >> 32).unwrap_or(0);
        let len = u32::try_from(p & END_MASK).unwrap_or(0);
        let end = start.saturating_add(len);
        let q10 = i32::from((p & Q10_BIT) != 0);
        raw.push((start, 1, q10));
        raw.push((end, -1, -q10));
    }
    raw.sort_unstable_by_key(|&(pos, _, _)| pos);
    let mut coalesced: Vec<(u32, i32, i32)> = Vec::with_capacity(raw.len());
    for (pos, da, dq) in raw {
        if let Some(last) = coalesced.last_mut()
            && last.0 == pos
        {
            last.1 += da;
            last.2 += dq;
        } else {
            coalesced.push((pos, da, dq));
        }
    }
    coalesced
}

fn sweep_chrom_coverage(
    chrom_id: u8,
    spans: &[u64],
    exons: &[&DisjointExonInterval],
    emit_bedgraph: bool,
) -> ChromSweepOut {
    let deltas = build_sorted_boundary_deltas(spans);
    let mut exon_sums: Vec<(u64, u64)> = vec![(0, 0); exons.len()];
    let mut out = ChromSweepOut {
        auc_all: 0,
        auc_q10: 0,
        exonic_auc_all: 0,
        exonic_auc_q10: 0,
        bedgraph: Vec::new(),
        exon_cov: Vec::with_capacity(exons.len()),
    };
    let (mut cur_all, mut cur_q10, mut ex_cursor) = (0i32, 0i32, 0usize);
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
        if emit_bedgraph {
            push_bedgraph_run(
                &mut out.bedgraph,
                chrom_id,
                (seg_s, seg_e),
                (val_all, val_q10),
            );
        }
        accumulate_exon_overlaps(
            exons,
            &mut exon_sums,
            &mut ex_cursor,
            ((seg_s, seg_e), (val_all, val_q10)),
            (&mut out.exonic_auc_all, &mut out.exonic_auc_q10),
        );
    }
    out.exon_cov = finalize_exon_coverage(exons, &exon_sums);
    out
}

fn push_bedgraph_run(
    bg: &mut Vec<BedGraphInterval>,
    chrom_id: u8,
    (start, end): (u32, u32),
    (depth_all, depth_q10): (u32, u32),
) {
    if let Some(last) = bg.last_mut()
        && last.chrom_id == chrom_id
        && last.end == start
        && last.depth_all == depth_all
        && last.depth_q10 == depth_q10
    {
        last.end = end;
    } else {
        bg.push(BedGraphInterval {
            chrom_id,
            start,
            end,
            depth_all,
            depth_q10,
        });
    }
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

/// Format `BedGraph` intervals as standard 4-column UCSC `BedGraph` text (`chrom\tstart\tend\tdepth`).
#[must_use]
pub fn format_bedgraph(intervals: &[BedGraphInterval], chrom_names: &[&str]) -> String {
    let mut out = String::with_capacity(intervals.len() * 32);
    for iv in intervals {
        if let Some(&chr) = chrom_names.get(usize::from(iv.chrom_id)) {
            let _ = writeln!(out, "{chr}\t{}\t{}\t{}", iv.start, iv.end, iv.depth_all);
        }
    }
    out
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
mod tests {
    use super::*;
    use crate::aligner_verify::{MAX_MATE_JUNCS, MAX_MATE_SPANS};
    use crate::realign::RealignTier;
    use crate::splicing::AlignedSpan;

    fn mock_spliced_mate(nh: u8, spans: &[(u32, u32)]) -> MateAlignment {
        let mut sp_arr = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
        for (i, &(s, e)) in spans.iter().enumerate() {
            sp_arr[i] = AlignedSpan::new(s, e, u16::try_from(e - s).unwrap_or(0));
        }
        MateAlignment {
            chrom_id: 0,
            is_rc: false,
            edit_distance: 0,
            core_edits: 0,
            soft_clipped: 0,
            alt_matches: 0,
            nh,
            r_start: 0,
            r_end: 100,
            indel_r_pos: 0,
            indel_delta: 0,
            tier: RealignTier::Tier0HammingVcf,
            span_cnt: u8::try_from(spans.len()).unwrap_or(0),
            junc_cnt: 0,
            spans: sp_arr,
            junctions: [crate::splicing::CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Forward);
                MAX_MATE_JUNCS],
        }
    }

    #[test]
    fn test_megadepth_prefix_sum_and_disjoint_exons() {
        let txs = vec![
            QuantTranscript {
                transcript_id: "tx1".to_owned(),
                gene_id: "ENSG1".to_owned(),
                gene_name: "G1".to_owned(),
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons: vec![(100, 200), (300, 400)],
            },
            QuantTranscript {
                transcript_id: "tx2".to_owned(),
                gene_id: "ENSG1".to_owned(),
                gene_name: "G1".to_owned(),
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons: vec![(150, 250), (300, 400)],
            },
        ];
        let disjoint = build_disjoint_exons(1, &txs);
        assert_eq!(disjoint.len(), 4);
        assert_eq!(
            disjoint
                .iter()
                .map(|d| (d.start, d.end))
                .collect::<Vec<_>>(),
            vec![(100, 150), (150, 200), (200, 250), (300, 400)]
        );
        let mut acc = CoverageAccumulator::new(1);
        let m_uniq = mock_spliced_mate(1, &[(100, 200), (300, 350)]);
        let m_multi = mock_spliced_mate(5, &[(150, 250)]);
        acc.record_mates(&[(Some(m_uniq), Some(m_multi))]);
        let cov = acc.finish(&disjoint, true);
        assert_eq!(cov.auc_all, 100 + 50 + 100);
        assert_eq!(cov.auc_q10, 100 + 50);
        assert_eq!(cov.exonic_auc_all, 250);
        assert_eq!(cov.exon_coverage[0].base_sum_all, 50);
        assert_eq!(cov.exon_coverage[1].base_sum_all, 100);
        assert_eq!(cov.exon_coverage[1].base_sum_q10, 50);
        let bg = format_bedgraph(&cov.bedgraph, &["chr1"]);
        assert!(bg.contains("chr1\t100\t150\t1\n"));
        assert!(bg.contains("chr1\t150\t200\t2\n"));
        assert!(bg.contains("chr1\t200\t250\t1\n"));
        assert!(bg.contains("chr1\t300\t350\t1\n"));
    }
}
