//! Separate long-read quality-control report (`--out-qc` under `--long`, `#422`).
//!
//! Accumulates read-level length/GC/Phred metrics while streaming FASTQ chunks (requiring no
//! id/quality spill file) and serializes `Option<u64>` fields as JSON `null` whenever the
//! producing pipeline step did not run.

use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;

const LR_QC_PAR_CHUNK: usize = 1_024;

/// Per-contig mapped read summary for long-read QC.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LongContigStat {
    pub chrom: String,
    pub length: u64,
    pub mapped_reads: u64,
    pub unique_mapped_reads: u64,
}

/// Optional downstream step counts attached to [`LongReadQcReport`]; `None` serializes as `null`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LongReadQcOptionalCounts {
    pub pass_snvs: Option<u64>,
    pub pass_indels: Option<u64>,
    pub rna_edit_sites: Option<u64>,
    pub phase_sets: Option<u64>,
    pub phased_reads: Option<u64>,
    pub asj_events: Option<u64>,
    pub fusion_calls: Option<u64>,
    pub expressed_genes: Option<u64>,
    pub fraser_introns: Option<u64>,
}

/// Long-read QC report emitted by `pulsar align --long ... --out-qc <out.json>`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LongReadQcReport {
    pub protocol: String,
    pub total_reads: u64,
    pub total_bases: u64,
    pub min_read_len: u32,
    pub max_read_len: u32,
    pub mean_read_len: f64,
    pub median_read_len: u32,
    pub n50_read_len: u32,
    pub gc_pct: f64,
    pub n_pct: f64,
    pub mean_phred_qual: f64,
    pub q10_pct: f64,
    pub q20_pct: f64,
    pub q30_pct: f64,
    pub mapped_reads: u64,
    pub unmapped_reads: u64,
    pub mapped_pct: f64,
    pub unique_mapped_reads: u64,
    pub multi_mapped_reads: u64,
    pub spliced_reads: u64,
    pub spliced_pct: f64,
    pub mean_aligned_len: f64,
    pub mean_mapq: f64,
    pub n_pass_snvs: Option<u64>,
    pub n_pass_indels: Option<u64>,
    pub n_rna_edit_sites: Option<u64>,
    pub n_phase_sets: Option<u64>,
    pub n_phased_reads: Option<u64>,
    pub n_asj_events: Option<u64>,
    pub n_fusion_calls: Option<u64>,
    pub n_expressed_genes: Option<u64>,
    pub n_fraser_introns: Option<u64>,
    pub idxstats: Vec<LongContigStat>,
}

impl LongReadQcReport {
    /// Serialize the report as deterministic pretty-printed JSON (`None` fields emit `null`).
    #[must_use]
    pub fn to_pretty_json(&self) -> String {
        let mut s = String::with_capacity(2_048);
        let _ = writeln!(
            s,
            "{{\n  \"protocol\": \"{}\",\n  \"total_reads\": {},\n  \"total_bases\": {},\n  \
             \"min_read_len\": {},\n  \"max_read_len\": {},\n  \"mean_read_len\": {:.4},\n  \
             \"median_read_len\": {},\n  \"n50_read_len\": {},\n  \"gc_pct\": {:.4},\n  \
             \"n_pct\": {:.4},\n  \"mean_phred_qual\": {:.4},\n  \"q10_pct\": {:.4},\n  \
             \"q20_pct\": {:.4},\n  \"q30_pct\": {:.4},\n  \"mapped_reads\": {},\n  \
             \"unmapped_reads\": {},\n  \"mapped_pct\": {:.4},\n  \"unique_mapped_reads\": {},\n  \
             \"multi_mapped_reads\": {},\n  \"spliced_reads\": {},\n  \"spliced_pct\": {:.4},\n  \
             \"mean_aligned_len\": {:.4},\n  \"mean_mapq\": {:.4},",
            escape_json_str(&self.protocol),
            self.total_reads,
            self.total_bases,
            self.min_read_len,
            self.max_read_len,
            self.mean_read_len,
            self.median_read_len,
            self.n50_read_len,
            self.gc_pct,
            self.n_pct,
            self.mean_phred_qual,
            self.q10_pct,
            self.q20_pct,
            self.q30_pct,
            self.mapped_reads,
            self.unmapped_reads,
            self.mapped_pct,
            self.unique_mapped_reads,
            self.multi_mapped_reads,
            self.spliced_reads,
            self.spliced_pct,
            self.mean_aligned_len,
            self.mean_mapq,
        );
        self.append_optional_and_idxstats_json(&mut s);
        s
    }

    fn append_optional_and_idxstats_json(&self, s: &mut String) {
        let opt = |v: Option<u64>| v.map_or_else(|| "null".to_owned(), |n| n.to_string());
        let _ = writeln!(
            s,
            "  \"n_pass_snvs\": {},\n  \"n_pass_indels\": {},\n  \"n_rna_edit_sites\": {},\n  \
             \"n_phase_sets\": {},\n  \"n_phased_reads\": {},\n  \"n_asj_events\": {},\n  \
             \"n_fusion_calls\": {},\n  \"n_expressed_genes\": {},\n  \"n_fraser_introns\": {},",
            opt(self.n_pass_snvs),
            opt(self.n_pass_indels),
            opt(self.n_rna_edit_sites),
            opt(self.n_phase_sets),
            opt(self.n_phased_reads),
            opt(self.n_asj_events),
            opt(self.n_fusion_calls),
            opt(self.n_expressed_genes),
            opt(self.n_fraser_introns),
        );
        s.push_str("  \"idxstats\": [");
        for (i, st) in self.idxstats.iter().enumerate() {
            let sep = if i + 1 == self.idxstats.len() {
                ""
            } else {
                ","
            };
            let _ = write!(
                s,
                "\n    {{\"chrom\": \"{}\", \"length\": {}, \"mapped_reads\": {}, \"unique_mapped_reads\": {}}}{sep}",
                escape_json_str(&st.chrom),
                st.length,
                st.mapped_reads,
                st.unique_mapped_reads,
            );
        }
        if !self.idxstats.is_empty() {
            s.push_str("\n  ");
        }
        s.push_str("]\n}\n");
    }
}

fn escape_json_str(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

#[derive(Debug, Default, Clone)]
struct ReadBaseTallies {
    total_reads: u64,
    total_bases: u64,
    acgtn: [u64; 5],
    qual_sum: u64,
    qual_bases: u64,
    q10_bases: u64,
    q20_bases: u64,
    q30_bases: u64,
}

impl ReadBaseTallies {
    fn merge_from(&mut self, other: &Self) {
        self.total_reads += other.total_reads;
        self.total_bases += other.total_bases;
        for i in 0..5 {
            self.acgtn[i] += other.acgtn[i];
        }
        self.qual_sum += other.qual_sum;
        self.qual_bases += other.qual_bases;
        self.q10_bases += other.q10_bases;
        self.q20_bases += other.q20_bases;
        self.q30_bases += other.q30_bases;
    }

    fn observe_read(&mut self, seq: &[u8], qual: &[u8]) {
        self.total_reads += 1;
        self.total_bases += u64::try_from(seq.len()).unwrap_or(u64::MAX);
        for &b in seq {
            let idx = match b | 0x20 {
                b'a' => 0,
                b'c' => 1,
                b'g' => 2,
                b't' => 3,
                _ => 4,
            };
            self.acgtn[idx] += 1;
        }
        if qual.len() == seq.len() {
            for &q in qual {
                let phred = q.saturating_sub(33);
                self.qual_sum += u64::from(phred);
                self.qual_bases += 1;
                self.q10_bases += u64::from(phred >= 10);
                self.q20_bases += u64::from(phred >= 20);
                self.q30_bases += u64::from(phred >= 30);
            }
        }
    }
}

/// Streaming long-read QC accumulator fed directly from FASTQ chunks without needing a spill.
#[derive(Debug, Default, Clone)]
pub struct LongReadQcAccumulator {
    bases: ReadBaseTallies,
    read_lengths: Vec<u32>,
}

impl LongReadQcAccumulator {
    /// Create an empty streaming long-read QC accumulator.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Observe a chunk of `(seq, qual)` long reads in parallel with deterministic reduction.
    pub fn observe_chunk(&mut self, reads: &[(&[u8], &[u8])]) {
        let partials: Vec<ReadBaseTallies> = reads
            .par_chunks(LR_QC_PAR_CHUNK)
            .map(|sub| {
                let mut acc = ReadBaseTallies::default();
                for &(seq, qual) in sub {
                    acc.observe_read(seq, qual);
                }
                acc
            })
            .collect();
        for p in &partials {
            self.bases.merge_from(p);
        }
        self.read_lengths.extend(
            reads
                .iter()
                .map(|(s, _)| u32::try_from(s.len()).unwrap_or(u32::MAX)),
        );
    }

    /// Finalize read-level, alignment-level, and optional downstream step statistics.
    #[must_use]
    pub fn finish(
        mut self,
        protocol: &str,
        contigs: &[IndexedChrom],
        alns: &[Option<LongReadAlignment>],
        optional: LongReadQcOptionalCounts,
    ) -> LongReadQcReport {
        self.read_lengths.sort_unstable();
        let (min_read_len, max_read_len, median_read_len, n50_read_len) =
            length_quantiles(&self.read_lengths, self.bases.total_bases);
        let b = &self.bases;
        let (aln_stats, idxstats) = summarize_alignment_stats(contigs, alns);
        LongReadQcReport {
            protocol: protocol.to_owned(),
            total_reads: b.total_reads,
            total_bases: b.total_bases,
            min_read_len,
            max_read_len,
            mean_read_len: ratio(b.total_bases, b.total_reads),
            median_read_len,
            n50_read_len,
            gc_pct: pct(b.acgtn[1] + b.acgtn[2], b.total_bases),
            n_pct: pct(b.acgtn[4], b.total_bases),
            mean_phred_qual: ratio(b.qual_sum, b.qual_bases),
            q10_pct: pct(b.q10_bases, b.qual_bases),
            q20_pct: pct(b.q20_bases, b.qual_bases),
            q30_pct: pct(b.q30_bases, b.qual_bases),
            mapped_reads: aln_stats.mapped,
            unmapped_reads: aln_stats.unmapped,
            mapped_pct: pct(aln_stats.mapped, b.total_reads),
            unique_mapped_reads: aln_stats.unique,
            multi_mapped_reads: aln_stats.multi,
            spliced_reads: aln_stats.spliced,
            spliced_pct: pct(aln_stats.spliced, aln_stats.mapped),
            mean_aligned_len: ratio(aln_stats.aligned_bases, aln_stats.mapped),
            mean_mapq: ratio(aln_stats.mapq_sum, aln_stats.mapped),
            n_pass_snvs: optional.pass_snvs,
            n_pass_indels: optional.pass_indels,
            n_rna_edit_sites: optional.rna_edit_sites,
            n_phase_sets: optional.phase_sets,
            n_phased_reads: optional.phased_reads,
            n_asj_events: optional.asj_events,
            n_fusion_calls: optional.fusion_calls,
            n_expressed_genes: optional.expressed_genes,
            n_fraser_introns: optional.fraser_introns,
            idxstats,
        }
    }
}

#[derive(Default)]
struct AlnTallies {
    mapped: u64,
    unmapped: u64,
    unique: u64,
    multi: u64,
    spliced: u64,
    aligned_bases: u64,
    mapq_sum: u64,
}

fn summarize_alignment_stats(
    contigs: &[IndexedChrom],
    alns: &[Option<LongReadAlignment>],
) -> (AlnTallies, Vec<LongContigStat>) {
    let mut stats = AlnTallies::default();
    let mut per_chr = vec![(0u64, 0u64); contigs.len()];
    for aln_opt in alns {
        let Some(aln) = aln_opt.as_ref().filter(|a| !a.is_secondary) else {
            stats.unmapped += 1;
            continue;
        };
        stats.mapped += 1;
        let is_unique = aln.num_hits <= 1;
        stats.unique += u64::from(is_unique);
        stats.multi += u64::from(!is_unique);
        stats.spliced += u64::from(!aln.junctions.is_empty());
        stats.aligned_bases += u64::from(aln.q_end.saturating_sub(aln.q_start));
        stats.mapq_sum += u64::from(aln.mapq);
        if let Some(entry) = per_chr.get_mut(usize::from(aln.chrom_id)) {
            entry.0 += 1;
            entry.1 += u64::from(is_unique);
        }
    }
    let idxstats = contigs
        .iter()
        .zip(per_chr)
        .map(|(c, (mapped_reads, unique_mapped_reads))| LongContigStat {
            chrom: c.name.clone(),
            length: u64::try_from(c.ref_seq.len()).unwrap_or(u64::MAX),
            mapped_reads,
            unique_mapped_reads,
        })
        .collect();
    (stats, idxstats)
}

fn length_quantiles(sorted: &[u32], total_bases: u64) -> (u32, u32, u32, u32) {
    let Some(&min_l) = sorted.first() else {
        return (0, 0, 0, 0);
    };
    let max_l = *sorted.last().unwrap_or(&min_l);
    let mid = sorted.len() >> 1;
    let med = if sorted.len().is_multiple_of(2) {
        sorted[mid - 1].midpoint(sorted[mid])
    } else {
        sorted[mid]
    };
    let half = total_bases.div_ceil(2);
    let mut cum = 0u64;
    let mut n50 = min_l;
    for &len in sorted.iter().rev() {
        cum += u64::from(len);
        if cum >= half {
            n50 = len;
            break;
        }
    }
    (min_l, max_l, med, n50)
}

#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn ratio(num: u64, den: u64) -> f64 {
    if den > 0 {
        num as f64 / den as f64
    } else {
        0.0
    }
}

#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn pct(num: u64, den: u64) -> f64 {
    if den > 0 {
        num as f64 / den as f64 * 100.0
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qc_long_serializes_unrun_steps_as_null_and_computes_n50() {
        let mut acc = LongReadQcAccumulator::new();
        let reads: [(&[u8], &[u8]); 3] = [
            (b"ACGTACGTAC", b"IIIIIIIIII"),
            (b"GGGGGGCCCC", b"5555555555"),
            (b"ACGTACGTACGTACGTACGT", b"IIIIIIIIIIIIIIIIIIII"),
        ];
        acc.observe_chunk(&reads);
        let alns = vec![
            Some(LongReadAlignment {
                chrom_id: 0,
                q_start: 0,
                q_end: 10,
                mapq: 60,
                num_hits: 1,
                ..LongReadAlignment::default()
            }),
            None,
            Some(LongReadAlignment {
                chrom_id: 0,
                q_start: 0,
                q_end: 20,
                mapq: 0,
                num_hits: 2,
                ..LongReadAlignment::default()
            }),
        ];
        let rep = acc.finish("ont-drna", &[], &alns, LongReadQcOptionalCounts::default());
        assert_eq!((rep.total_reads, rep.total_bases), (3, 40));
        assert_eq!(
            (rep.min_read_len, rep.median_read_len, rep.max_read_len),
            (10, 10, 20)
        );
        assert_eq!(rep.n50_read_len, 20);
        assert_eq!(
            (
                rep.mapped_reads,
                rep.unmapped_reads,
                rep.unique_mapped_reads,
                rep.multi_mapped_reads
            ),
            (2, 1, 1, 1)
        );
        let json = rep.to_pretty_json();
        assert!(json.contains("\"n_pass_snvs\": null"), "{json}");
        assert!(json.contains("\"n_fusion_calls\": null"), "{json}");
        assert!(json.contains("\"n_expressed_genes\": null"), "{json}");
        assert!(json.contains("\"n_fraser_introns\": null"), "{json}");
    }
}
