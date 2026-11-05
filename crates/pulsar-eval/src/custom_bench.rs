//! Custom whole-genome benchmark runner, callable RNA-seq BED interval builder,
//! and `H9` cohort Markdown report formatter.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexSnp, PairedStreamState, VariantSplicedIndex,
};
use pulsar_core::quant::{GeneQuantIndex, format_gene_quant_tsv};
use pulsar_core::splicing::{AlignedSpan, Fraser2CohortOutlier};
use pulsar_io::bam_min::write_paired_bam_file_with_rg_and_cl;
use pulsar_io::cram::write_paired_cram_file;
use pulsar_io::error::IoError;
use pulsar_io::fasta::FastaContig;
use pulsar_io::ga4gh::{
    Fraser2SpliceRecord, append_paired_sam_records_with_rg, build_fraser2_records, extract_rg_id,
    format_fraser2_tsv,
};
use pulsar_io::hugepage::write_pidx_raw_tables;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::cohort_screen::INTRON_JACCARD_SCREEN_LABEL;
use crate::h9_cohort::{H9LargeCohortReport, PeWholeGenomeSample};
use crate::real_data::{EvalError, frags_per_sec};
use crate::{for_each_paired_fastq_chunk_with_ids, load_or_build_spliced_index, open_sam_writer};

/// Maximum paired-end fragments buffered in RAM for coordinate-sorted BAM/CRAM output (`#228`).
pub const MAX_IN_MEMORY_BAM_PAIRS: usize = 25_000_000;

/// Callable RNA-seq BED regions intersected with GIAB high-confidence intervals (`#6`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallableRnaBed {
    pub dp4_intervals: Vec<(u8, u32, u32)>,
    pub dp10_intervals: Vec<(u8, u32, u32)>,
    pub dp4_bases: usize,
    pub dp10_bases: usize,
}

fn coalesce_intervals(mut ivs: Vec<(u8, u32, u32)>) -> Vec<(u8, u32, u32)> {
    ivs.retain(|&(_, s, e)| s < e);
    ivs.sort_unstable();
    let mut out: Vec<(u8, u32, u32)> = Vec::with_capacity(ivs.len());
    for (c, s, e) in ivs {
        if let Some(last) = out.last_mut()
            && last.0 == c
            && s <= last.2
        {
            last.2 = last.2.max(e);
        } else {
            out.push((c, s, e));
        }
    }
    out
}

fn intersect_interval_sets(
    left: &[(u8, u32, u32)],
    right: &[(u8, u32, u32)],
) -> Vec<(u8, u32, u32)> {
    let (mut idx_a, mut idx_b, mut out) = (0usize, 0usize, Vec::new());
    while idx_a < left.len() && idx_b < right.len() {
        let ((ca, sa, ea), (cb, sb, eb)) = (left[idx_a], right[idx_b]);
        if ca < cb || (ca == cb && ea <= sb) {
            idx_a += 1;
        } else if cb < ca || (ca == cb && eb <= sa) {
            idx_b += 1;
        } else {
            let start = sa.max(sb);
            let end = ea.min(eb);
            if start < end {
                out.push((ca, start, end));
            }
            if ea < eb {
                idx_a += 1;
            } else {
                idx_b += 1;
            }
        }
    }
    coalesce_intervals(out)
}

fn intervals_at_min_dp(rna_spans: &[(u8, u32, u32)], min_dp: u32) -> Vec<(u8, u32, u32)> {
    let mut deltas: BTreeMap<(u8, u32), i32> = BTreeMap::new();
    for &(cid, s, e) in rna_spans {
        if s < e {
            *deltas.entry((cid, s)).or_insert(0) += 1;
            *deltas.entry((cid, e)).or_insert(0) -= 1;
        }
    }
    let mut raw = Vec::new();
    let (mut cur_cid, mut prev_pos, mut dp) = (u8::MAX, 0u32, 0i32);
    let min_dp_i = i32::try_from(min_dp).unwrap_or(i32::MAX);
    for ((cid, pos), d) in deltas {
        if cid != cur_cid {
            cur_cid = cid;
            prev_pos = pos;
            dp = d;
            continue;
        }
        if dp >= min_dp_i && pos > prev_pos {
            raw.push((cid, prev_pos, pos));
        }
        prev_pos = pos;
        dp += d;
    }
    coalesce_intervals(raw)
}

/// Build callable RNA-seq BED intervals (`GIAB_highconf.bed ∩ (RNA_DP >= min_dp)`) for `DP >= 4` and `DP >= 10` (`#6`).
#[must_use]
pub fn build_callable_rna_bed(
    giab_highconf_bed: &[(u8, u32, u32)],
    rna_aligned_spans: &[(u8, u32, u32)],
) -> CallableRnaBed {
    let hc = coalesce_intervals(giab_highconf_bed.to_vec());
    let dp4_raw = intervals_at_min_dp(rna_aligned_spans, 4);
    let dp10_raw = intervals_at_min_dp(rna_aligned_spans, 10);
    let dp4_intervals = intersect_interval_sets(&hc, &dp4_raw);
    let dp10_intervals = intersect_interval_sets(&hc, &dp10_raw);
    let dp4_bases = dp4_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    let dp10_bases = dp10_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    CallableRnaBed {
        dp4_intervals,
        dp10_intervals,
        dp4_bases,
        dp10_bases,
    }
}

/// Convert aligned spans on a single chromosome into `(chrom_id, start, end)` tuples for [`build_callable_rna_bed`].
#[must_use]
pub fn spans_to_bed_tuples(chrom_id: u8, spans: &[AlignedSpan]) -> Vec<(u8, u32, u32)> {
    spans
        .iter()
        .filter(|s| s.end > s.start)
        .map(|s| (chrom_id, s.start, s.end))
        .collect()
}

/// Parse 3-column BED text (`chrom\tstart\tend`) into `(chrom_id, start_0b, end_0b)` intervals.
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn parse_bed_intervals(
    bed_text: &str,
    cname_map: &FxHashMap<String, u8>,
) -> Vec<(u8, u32, u32)> {
    let mut out = Vec::new();
    for line in bed_text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let (Some(chr), Some(st_s), Some(en_s)) = (cols.next(), cols.next(), cols.next()) else {
            continue;
        };
        if let (Some(&cid), Ok(st), Ok(en)) =
            (cname_map.get(chr), st_s.parse::<u32>(), en_s.parse::<u32>())
            && st < en
        {
            out.push((cid, st, en));
        }
    }
    coalesce_intervals(out)
}

/// Format `(chrom_id, start_0b, end_0b)` intervals as standard 3-column BED text.
#[must_use]
pub fn format_callable_bed(intervals: &[(u8, u32, u32)], contig_names: &[String]) -> String {
    let mut out = String::new();
    for &(cid, s, e) in intervals {
        if let Some(name) = contig_names.get(cid as usize) {
            out.push_str(name);
            out.push('\t');
            out.push_str(&s.to_string());
            out.push('\t');
            out.push_str(&e.to_string());
            out.push('\n');
        }
    }
    out
}

/// Input specification for [`run_custom_genome_benchmark`].
#[derive(Debug, Clone, Default)]
pub struct CustomGenomeBenchSpec {
    pub fasta: PathBuf,
    pub gtf: Option<PathBuf>,
    pub vcf: Option<PathBuf>,
    pub prebuilt_pidx: Option<PathBuf>,
    pub fastq_pairs: Vec<(PathBuf, PathBuf)>,
    pub primary_only: bool,
    pub align_cfg: AlignConfig,
    pub rg_line: Option<String>,
    pub pg_line: Option<String>,
    pub out_sam: Option<PathBuf>,
    pub out_bam: Option<PathBuf>,
    pub out_cram: Option<PathBuf>,
    pub out_fraser: Option<PathBuf>,
    pub out_counts: Option<PathBuf>,
    pub save_index: Option<PathBuf>,
}

/// Output metrics from [`run_custom_genome_benchmark`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CustomGenomeBenchReport {
    pub contigs_indexed: usize,
    pub total_bases: usize,
    pub gtf_transcripts: usize,
    pub vcf_snps: usize,
    pub virtual_windows: usize,
    pub total_seeds: usize,
    pub primary_buckets: usize,
    pub overflow_buckets: usize,
    pub index_build_ms: f64,
    pub index_mbp_per_sec: f64,
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub vcf_alt_phased_fragments: usize,
    pub ase_informative_sites: usize,
    pub fraser_junctions: usize,
    pub expressed_genes: usize,
    pub align_ms: f64,
    pub fragments_per_sec: f64,
}

fn io_file_err(path: &Path, source: std::io::Error) -> EvalError {
    EvalError::Io(IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

fn write_text_file(path: &Path, text: &str) -> Result<(), EvalError> {
    std::fs::write(path, text).map_err(|s| io_file_err(path, s))
}

fn stream_align_and_write_outputs(
    spec: &CustomGenomeBenchSpec,
    fa_contigs: &[FastaContig],
    index: &VariantSplicedIndex,
) -> Result<AlignBatchSummary, EvalError> {
    let (rg, pg) = (spec.rg_line.as_deref(), spec.pg_line.as_deref());
    let rg_id = rg.and_then(extract_rg_id);
    let mut sam_writer = spec
        .out_sam
        .as_deref()
        .map(|p| open_sam_writer(p, fa_contigs, rg, pg).map(|w| (p, w)))
        .transpose()?;
    let chr_names: Vec<&str> = index.chroms.iter().map(|c| c.name.as_str()).collect();
    // shortcut: BAM/CRAM writers sort records in memory up to MAX_IN_MEMORY_BAM_PAIRS (25M pairs)
    let keep_bam = spec.out_bam.is_some() || spec.out_cram.is_some();
    let (mut bam_pairs, mut bam_mates) = (Vec::new(), Vec::new());
    let mut stream = PairedStreamState::new(&spec.align_cfg);
    let (mut pairs_2bit, mut mates) = (Vec::with_capacity(16_384), Vec::with_capacity(16_384));
    let mut sam_buf = String::with_capacity(65_536);
    for (r1_p, r2_p) in &spec.fastq_pairs {
        for_each_paired_fastq_chunk_with_ids(r1_p, r2_p, 16_384, |chunk| {
            if keep_bam && bam_pairs.len() + chunk.len() > MAX_IN_MEMORY_BAM_PAIRS {
                let detail = format!(
                    "in-memory BAM/CRAM sorting cap ({MAX_IN_MEMORY_BAM_PAIRS} pairs) exceeded; stream --out-sam | samtools sort"
                );
                return Err(EvalError::Io(IoError::Parse {
                    path: r1_p.clone(),
                    detail,
                }));
            }
            pairs_2bit.clear();
            pairs_2bit.extend(chunk.iter().map(|p| (p.r1, p.r2)));
            stream.align_and_record_chunk(index, &pairs_2bit, &spec.align_cfg, &mut mates);
            if let Some((sam_p, w)) = &mut sam_writer {
                sam_buf.clear();
                for (p, (m1, m2)) in chunk.iter().zip(&mates) {
                    let pair = (m1.as_ref(), m2.as_ref());
                    let id = rg_id.as_deref();
                    append_paired_sam_records_with_rg(&mut sam_buf, p, pair, &chr_names, id);
                }
                w.write_all(sam_buf.as_bytes())
                    .map_err(|s| io_file_err(sam_p, s))?;
            }
            if keep_bam {
                bam_pairs.extend_from_slice(chunk);
                bam_mates.extend_from_slice(&mates);
            }
            Ok::<(), EvalError>(())
        })?;
    }
    if let Some((sam_p, mut w)) = sam_writer {
        w.flush().map_err(|s| io_file_err(sam_p, s))?;
    }
    if let Some(bam_p) = &spec.out_bam {
        write_paired_bam_file_with_rg_and_cl(bam_p, fa_contigs, &bam_pairs, &bam_mates, (rg, pg))?;
    }
    if let Some(cram_p) = &spec.out_cram {
        write_paired_cram_file(cram_p, fa_contigs, &bam_pairs, &bam_mates)?;
    }
    Ok(stream.finish(index, &spec.align_cfg))
}

fn build_splicing_records_and_save_index(
    spec: &CustomGenomeBenchSpec,
    fa_contigs: &[FastaContig],
    index: &VariantSplicedIndex,
    snps: &[IndexSnp],
    summary: &AlignBatchSummary,
) -> Result<Vec<Fraser2SpliceRecord>, EvalError> {
    if let Some(pidx_p) = &spec.save_index {
        let block_slices: Vec<&[_]> = index.chroms.iter().map(|c| c.blocks.as_slice()).collect();
        let (prim, ovf) = (&index.hash_index.primary, &index.hash_index.overflow);
        let counts = (index.total_seeds as u64, index.virtual_windows.len() as u64);
        write_pidx_raw_tables(pidx_p, prim, ovf, &block_slices, counts).map_err(|source| {
            EvalError::Io(IoError::File {
                path: pidx_p.clone(),
                source,
            })
        })?;
    }
    if spec.out_fraser.is_none() {
        return Ok(Vec::new());
    }
    let outliers: Vec<Fraser2CohortOutlier> = summary
        .jaccard_rows
        .iter()
        .map(|r| {
            let td = (r.donor_split_sum + r.acceptor_split_sum).saturating_sub(r.split_count)
                + r.unsplit_donor
                + r.unsplit_acceptor;
            Fraser2CohortOutlier {
                sample_idx: 0,
                row: *r,
                total_denom: td,
                cohort_mean_jaccard: r.jaccard,
                delta_jaccard: 0.0,
                z_score: 0.0,
                p_value: 1.0,
                padj_fdr: 1.0,
            }
        })
        .collect();
    let records = build_fraser2_records("SAMPLE_1", fa_contigs, &outliers, snps);
    if let Some(fr_p) = &spec.out_fraser {
        write_text_file(fr_p, &format_fraser2_tsv(&records))?;
    }
    Ok(records)
}

fn build_bench_report(
    index: &VariantSplicedIndex,
    (gtf_transcripts, vcf_snps, expressed_genes): (usize, usize, usize),
    (index_build_ms, align_ms): (f64, f64),
    summary: &AlignBatchSummary,
) -> CustomGenomeBenchReport {
    let total_bases: usize = index.chroms.iter().map(|c| c.ref_seq.len()).sum();
    let ase_informative_sites = summary
        .jaccard_rows
        .iter()
        .filter(|r| r.h1_alt_count + r.h2_ref_count > 0)
        .count();
    #[expect(clippy::cast_precision_loss, reason = "bases fit in f64")]
    let index_mbp_per_sec = if index_build_ms > 0.0 {
        (total_bases as f64) / (index_build_ms * 1_000.0)
    } else {
        0.0
    };
    CustomGenomeBenchReport {
        contigs_indexed: index.chroms.len(),
        total_bases,
        gtf_transcripts,
        vcf_snps,
        virtual_windows: index.virtual_windows.len(),
        total_seeds: index.total_seeds,
        primary_buckets: index.hash_index.primary.len(),
        overflow_buckets: index.hash_index.overflow.len(),
        index_build_ms,
        index_mbp_per_sec,
        total_fragments: summary.total_fragments,
        mapped_fragments: summary.mapped_fragments,
        spliced_fragments: summary.spliced_fragments,
        vcf_alt_phased_fragments: summary.vcf_alt_phased_fragments,
        ase_informative_sites,
        fraser_junctions: summary.jaccard_rows.len(),
        expressed_genes,
        align_ms,
        fragments_per_sec: frags_per_sec(summary.total_fragments, align_ms),
    }
}

/// Benchmark indexing and paired-end alignment on an arbitrary FASTA (+ optional GTF, VCF, FASTQs).
///
/// # Errors
/// Returns [`EvalError`] if any input path cannot be read or parsed.
pub fn run_custom_genome_benchmark(
    spec: &CustomGenomeBenchSpec,
) -> Result<(CustomGenomeBenchReport, Vec<Fraser2SpliceRecord>), EvalError> {
    let mut loaded = load_or_build_spliced_index(
        &spec.fasta,
        spec.gtf.as_deref(),
        spec.vcf.as_deref(),
        spec.prebuilt_pidx.as_deref(),
        spec.primary_only,
    )?;
    if spec.out_sam.is_none()
        && spec.out_bam.is_none()
        && spec.out_cram.is_none()
        && spec.out_fraser.is_none()
    {
        loaded.fa_contigs = Vec::new();
    }
    let t1 = Instant::now();
    let summary = stream_align_and_write_outputs(spec, &loaded.fa_contigs, &loaded.index)?;
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let gf_records = build_splicing_records_and_save_index(
        spec,
        &loaded.fa_contigs,
        &loaded.index,
        &loaded.snps,
        &summary,
    )?;
    drop(loaded.fa_contigs);
    let q_recs =
        GeneQuantIndex::build(loaded.index.chroms.len(), &loaded.q_txs).quantify_batch(&summary);
    let expressed = q_recs.iter().filter(|r| r.raw_fragments > 0).count();
    if let Some(cnt_p) = &spec.out_counts {
        let chr_names: Vec<String> = loaded.index.chroms.iter().map(|c| c.name.clone()).collect();
        write_text_file(cnt_p, &format_gene_quant_tsv(&q_recs, &chr_names))?;
    }
    Ok((
        build_bench_report(
            &loaded.index,
            (loaded.txs.len(), loaded.snps.len(), expressed),
            (loaded.build_ms, align_ms),
            &summary,
        ),
        gf_records,
    ))
}

impl H9LargeCohortReport {
    /// Render a Markdown summary table for `results/H9_large_scale_cohorts.md`.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(4_096);
        self.write_header_and_h9a(&mut s);
        self.write_h9b_table(&mut s);
        self.write_h9c_table(&mut s);
        s
    }

    #[rustfmt::skip]
    fn write_header_and_h9a(&self, s: &mut String) {
        let g = &self.hg002_truth;
        let (sp, sr, sf) = (g.snp_precision * 100.0, g.snp_recall * 100.0, g.snp_f1 * 100.0);
        let (ip, ser) = (g.indel_precision * 100.0, g.switch_error_rate * 100.0);
        let _ = writeln!(
            s,
            "## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index\n\n\
             - **Reference:** `{}` chromosomes (`{}` bp), `{}` GTF transcripts, `{}` virtual splice windows\n\
             - **Hash Table:** `{}` syncmer seeds (`{}` primary 64B buckets, `{}` overflow buckets)\n\
             - **Build Speed & Memory:** `{:.2} ms` (`{:.2} Mbp/s`), Peak RSS `{:.1} MiB`\n\n\
             ## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`{}` ONT dRNA Replicates)\n\n\
             | Metric | Value |\n|---|---:|\n\
             | ONT `directRNA` Reads (Mapped / Spliced) | `{}` (`{}` / `{}`) |\n\
             | External `hap.py` + `whatshap` Verified (`Gate`) | `{}` (`{}`) |\n\
             | Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `{}` / `{}` |\n\
             | Throughput (`Align + Refine + Phase`) | `{:.0} reads/s` (`{:.2} Mbp/s`, `{:.2} ms`) |\n\
             | GIAB `hap.py` Truth-Matched / Called SNPs | `{} / {}` |\n\
             | Germline SNP Precision / Recall / `F1` | `{sp:.2}%` / `{sr:.2}%` / `{sf:.2}%` |\n\
             | Phased Indels (`TP / Called`, Precision) | `{} / {}` (`{ip:.2}%`) |\n\
             | `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `{}` / `{}` |\n\
             | Multi-SNP Phase Sets (`PS`) / Phased Reads | `{}` / `{}` |\n\
             | `whatshap compare` Switch Errors (`SER`) | `{} / {}` (`{ser:.2}%`) |\n\
             | `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `{}` / `{}` / `{}` |\n",
            self.contigs_indexed, self.total_genome_bases, self.gtf_transcripts, self.virtual_windows,
            self.total_seeds, self.primary_buckets, self.overflow_buckets,
            self.index_build_ms, self.index_mbp_per_sec, self.peak_rss_mib, g.ont_replicates,
            g.ont_total_reads, g.ont_mapped_reads, g.ont_spliced_reads,
            g.external_oracle_verified, g.gate_passed,
            g.callable_bases_dp4, g.callable_bases_dp10,
            g.ont_reads_per_sec, g.ont_mbp_per_sec, g.ont_align_phase_ms,
            g.true_positive_snps, g.called_germline_snps, g.true_positive_indels, g.called_indels,
            g.rna_edit_atoi_filtered, g.rna_edit_ctou_filtered, g.phase_sets, g.phased_reads,
            g.switch_errors, g.phased_adjacent_pairs, g.snapped_junctions, g.rescued_softclips, g.asj_loci
        );
    }

    #[rustfmt::skip]
    fn write_h9b_table(&self, s: &mut String) {
        let n_sg = self.sgnex_samples.len();
        let _ = writeln!(
            s,
            "## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = {n_sg}`, `{}` Reads, `{:.0} reads/s`, `{:.2} Mbp/s`)\n\n\
             | Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |\n\
             |---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.sgnex_total_reads, self.sgnex_overall_reads_per_sec, self.sgnex_overall_mbp_per_sec
        );
        let iter: Box<dyn Iterator<Item = _>> = if n_sg <= 25 {
            Box::new(self.sgnex_samples.iter())
        } else {
            Box::new(self.sgnex_samples[..15].iter().chain(&self.sgnex_samples[n_sg - 5..]))
        };
        for c in iter {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({} / {}) | {} ({}) | {} | {} ({}) | {} / {} | {} ({}) | {:.1} | {:.0} r/s ({:.2} Mbp/s) |",
                c.cell_line, c.protocol, c.total_reads, c.mapped_reads, c.spliced_reads,
                c.germline_het_snps, c.phased_indels, c.rna_edit_atoi, c.phase_sets, c.phased_reads,
                c.snapped_junctions, c.rescued_softclips, c.asj_junctions, c.cis_asj_count,
                c.align_phase_ms, c.reads_per_sec, c.mbp_per_sec
            );
        }
        if n_sg > 25 {
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_sg}; all {n_sg} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
            );
        }
        let _ = writeln!(s);
    }

    fn write_h9c_table(&self, s: &mut String) {
        let geuv_cnt = self
            .pe_samples
            .iter()
            .filter(|p| p.sample_id.starts_with("GEUV_"))
            .count();
        let _ = writeln!(
            s,
            "## 4. `H9C` — `Geuvadis` {geuv_cnt}-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = {}`, `{}` PE Frags, `{:.0} frags/s`)\n\n\
             - **Multi-Sample `{INTRON_JACCARD_SCREEN_LABEL}` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `{}` significant aberrant splicing outliers across `{}` unique splice junctions\n\n\
             ### Population-Stratified Cohort Summary\n\n\
             | Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|---:|",
            self.pe_samples.len(),
            self.pe_total_fragments,
            self.pe_overall_fragments_per_sec,
            self.fraser2_significant_outliers,
            self.fraser2_unique_cohort_junctions
        );
        self.write_pe_stratum_row(s, "`HG002` (GIAB Reference)", |p| {
            p.sample_id.starts_with("HG002")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth)", |p| {
            p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops)", |p| {
            p.sample_id.starts_with("MAGE_") && !p.sample_id.starts_with("MAGE_FULL-")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/African `HG00*`", |p| {
            p.sample_id.starts_with("GEUV_HG")
        });
        self.write_pe_stratum_row(s, "`Geuvadis` European/Yoruba `NA*`", |p| {
            p.sample_id.starts_with("GEUV_NA")
        });
        self.write_pe_stratum_row(s, "**All PE Cohort Total**", |_| true);
        self.write_pe_sample_table(s);
    }

    fn write_pe_sample_table(&self, s: &mut String) {
        let _ = writeln!(
            s,
            "\n### Per-Sample Paired-End Table\n\n\
             | Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |\n\
             |---|---:|---:|---:|---:|---:|---:|---:|"
        );
        let n_pe = self.pe_samples.len();
        if n_pe <= 25 {
            for p in &self.pe_samples {
                Self::write_pe_sample_row(s, p);
            }
        } else {
            for p in self.pe_samples[..15]
                .iter()
                .chain(&self.pe_samples[n_pe - 5..])
            {
                Self::write_pe_sample_row(s, p);
            }
            let _ = writeln!(
                s,
                "\n_Showing 20 representative samples out of {n_pe}; all {n_pe} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._"
            );
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn write_pe_stratum_row<F: Fn(&PeWholeGenomeSample) -> bool>(
        &self,
        s: &mut String,
        label: &str,
        pred: F,
    ) {
        let group: Vec<&PeWholeGenomeSample> = self.pe_samples.iter().filter(|p| pred(p)).collect();
        if group.is_empty() {
            return;
        }
        let n_f = group.len() as f64;
        let frags: usize = group.iter().map(|p| p.total_fragments).sum();
        let mapped: usize = group.iter().map(|p| p.mapped_fragments).sum();
        let spliced: usize = group.iter().map(|p| p.spliced_fragments).sum();
        let avg_j = group.iter().map(|p| p.jaccard_junctions).sum::<usize>() as f64 / n_f;
        let avg_se = group.iter().map(|p| p.outrigger_se).sum::<usize>() as f64 / n_f;
        let avg_mxe = group.iter().map(|p| p.outrigger_mxe).sum::<usize>() as f64 / n_f;
        let total_ms: f64 = group.iter().map(|p| p.align_ms).sum();
        let fps = frags as f64 / (total_ms / 1_000.0).max(1e-9);
        let _ = writeln!(
            s,
            "| {label} | {} | {frags} | {mapped} | {spliced} | {avg_j:.1} | {avg_se:.1} / {avg_mxe:.1} | {total_ms:.1} | {fps:.0} |",
            group.len()
        );
    }

    fn write_pe_sample_row(s: &mut String, p: &PeWholeGenomeSample) {
        let _ = writeln!(
            s,
            "| `{}` | {} | {} | {} | {} | {} / {} | {:.1} | {:.0} |",
            p.sample_id,
            p.total_fragments,
            p.mapped_fragments,
            p.spliced_fragments,
            p.jaccard_junctions,
            p.outrigger_se,
            p.outrigger_mxe,
            p.align_ms,
            p.fragments_per_sec
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::aligner::{IndexContig, align_paired_batch};
    use pulsar_core::seq::{PackedRead2Bit, mix64};

    #[test]
    fn paired_stream_state_matches_align_paired_batch_variant_calls_and_ase_dedup() {
        let ref_seq: Vec<u8> = (0..1_024u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize])
            .collect();
        let snp_pos = 200u32;
        let alt_b = match ref_seq[snp_pos as usize] {
            b'A' => b'G',
            _ => b'A',
        };
        let ctg = [IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }];
        let snps = [IndexSnp {
            chrom_id: 0,
            pos_0b: snp_pos,
            alt_base: alt_b,
        }];
        let idx = VariantSplicedIndex::build(&ctg, &snps, &[]);
        let mut alt_seq = ref_seq.clone();
        alt_seq[snp_pos as usize] = alt_b;
        let q = [b'I'; 100];
        let r1_alt = PackedRead2Bit::from_ascii(&alt_seq[150..250], &q);
        let r2_ov = PackedRead2Bit::from_ascii(&alt_seq[160..260], &q).revcomp();
        let r1_ref = PackedRead2Bit::from_ascii(&ref_seq[150..250], &q);
        let r2_ref = PackedRead2Bit::from_ascii(&ref_seq[160..260], &q).revcomp();
        let mut pairs = vec![(r1_alt, r2_ov); 8];
        pairs.extend(std::iter::repeat_n((r1_ref, r2_ref), 8));
        let cfg = AlignConfig::default();
        let batch = align_paired_batch(&idx, &pairs, &cfg);
        let mut stream = PairedStreamState::new(&cfg);
        let mut mates = Vec::new();
        stream.align_and_record_chunk(&idx, &pairs[..6], &cfg, &mut mates);
        stream.align_and_record_chunk(&idx, &pairs[6..], &cfg, &mut mates);
        let streamed = stream.finish(&idx, &cfg);
        assert_eq!(batch.variant_calls.len(), 1);
        assert_eq!(streamed.mapped_fragments, batch.mapped_fragments);
        assert_eq!(
            streamed.vcf_alt_phased_fragments,
            batch.vcf_alt_phased_fragments
        );
        assert_eq!(streamed.variant_calls, batch.variant_calls);
        assert_eq!(streamed.loci, batch.loci);
    }
}
