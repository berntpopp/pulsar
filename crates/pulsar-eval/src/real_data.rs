//! End-to-end real human RNA-seq + `VCF` + `FRASER` 2.0 cohort validation (`H5`).
//!
//! Validates `GIAB` `GM12878` `rnavar` (`FASTQ` + `VCF` + `STAR` `BAM` concordance)
//! and `Geuvadis` `chrX_subset` 4-sample cohort with inline `FRASER` 2.0 and `Outrigger` tensors,
//! plus optional Ensembl `GRCh38` chromosome 22 index benchmark.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex,
    align_pair_mates, align_paired_batch,
};
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::quant::{GeneQuantIndex, QuantTranscript, format_gene_quant_tsv};
use pulsar_core::splicing::Fraser2CohortOutlier;
use pulsar_io::bam_min::{read_bam_fragments, write_paired_bam_file};
use pulsar_io::cram::write_paired_cram_file;
use pulsar_io::error::IoError;
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::fastq::{FastqPair, read_fastq_pairs};
use pulsar_io::ga4gh::{
    Fraser2SpliceRecord, append_paired_sam_records, build_fraser2_records, format_fraser2_tsv,
    format_sam_header,
};
use pulsar_io::gtf::{read_gtf_transcripts, to_quant_transcripts};
use pulsar_io::hugepage::write_pidx_raw_tables;
use pulsar_io::vcf::read_vcf_variants;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

/// Error during `H5` real data evaluation.
#[derive(Debug, thiserror::Error)]
pub enum EvalError {
    #[error("I/O error: {0}")]
    Io(#[from] IoError),
    #[error("missing dataset at {0}")]
    MissingData(String),
}

/// Evaluation metrics on `GIAB` `GM12878` `rnavar` dataset.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RnavarCohortMetrics {
    pub contig_bases: usize,
    pub vcf_snps_loaded: usize,
    pub gtf_transcripts: usize,
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub vcf_alt_phased_fragments: usize,
    pub star_comparable_fragments: usize,
    pub star_locus_concordant: usize,
    pub star_concordance_rate: f64,
    pub discovered_junctions: usize,
    pub index_ms: f64,
    pub align_ms: f64,
    pub fragments_per_sec: f64,
}

/// Evaluation metrics on `Geuvadis` 4-sample human cohort on chromosome X.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeuvadisChrxMetrics {
    pub contig_bases: usize,
    pub gtf_transcripts: usize,
    pub samples_aligned: usize,
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub total_jaccard_junctions: usize,
    pub outrigger_se_events: usize,
    pub outrigger_mxe_events: usize,
    pub err188383_star_comparable: usize,
    pub err188383_star_concordant: usize,
    pub err188383_concordance_rate: f64,
    pub index_ms: f64,
    pub align_ms: f64,
    pub fragments_per_sec: f64,
}

/// Benchmark metrics for Ensembl `GRCh38` chromosome 22 index.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Grch38Chr22IndexMetrics {
    pub contig_name: String,
    pub total_bases: usize,
    pub acgt_bases: usize,
    pub total_seeds: usize,
    pub primary_buckets: usize,
    pub overflow_buckets: usize,
    pub index_build_ms: f64,
    pub mbp_per_sec: f64,
}

/// Complete `H5` real human RNA-seq validation report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H5RealDataReport {
    pub rnavar: RnavarCohortMetrics,
    pub geuvadis_chrx: GeuvadisChrxMetrics,
    pub grch38_chr22: Option<Grch38Chr22IndexMetrics>,
}

impl H5RealDataReport {
    /// Generate a structured Markdown summary report.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(1_024);
        let (r, g) = (&self.rnavar, &self.geuvadis_chrx);
        let (r_b, r_s, r_g) = (r.contig_bases, r.vcf_snps_loaded, r.gtf_transcripts);
        let (r_tot, r_map, r_spl) = (r.total_fragments, r.mapped_fragments, r.spliced_fragments);
        let (r_vcf, r_j) = (r.vcf_alt_phased_fragments, r.discovered_junctions);
        let (r_conc, r_comp) = (r.star_locus_concordant, r.star_comparable_fragments);
        let (r_fps, r_idx, r_aln) = (r.fragments_per_sec, r.index_ms, r.align_ms);
        let (g_ns, g_tot, g_map) = (g.samples_aligned, g.total_fragments, g.mapped_fragments);
        let (g_spl, g_j) = (g.spliced_fragments, g.total_jaccard_junctions);
        let (g_se, g_mxe) = (g.outrigger_se_events, g.outrigger_mxe_events);
        let (g_conc, g_comp) = (g.err188383_star_concordant, g.err188383_star_comparable);
        let (r_pct, g_pct) = (
            r.star_concordance_rate * 100.0,
            g.err188383_concordance_rate * 100.0,
        );
        let (g_fps, g_idx, g_aln) = (g.fragments_per_sec, g.index_ms, g.align_ms);
        let _ = write!(
            s,
            "# PULSAR `H5` Real Data Report\n\n## `GIAB` `GM12878` `rnavar`\n- Bases: {r_b}, SNPs: {r_s}, GTFs: {r_g}\n- Frags: {r_tot} (mapped: {r_map}, spliced: {r_spl}, phased ALT: {r_vcf})\n- `STAR` Concordance: {r_conc} / {r_comp} ({r_pct:.2}%), Discovered junctions: {r_j}\n- Throughput: {r_fps:.1} frags/sec (index: {r_idx:.1} ms, align: {r_aln:.1} ms)\n\n## `Geuvadis` `chrX_subset` Cohort\n- Samples: {g_ns}, Frags: {g_tot} (mapped: {g_map}, spliced: {g_spl})\n- `FRASER` 2.0 junctions: {g_j}, Outrigger SE: {g_se}, Outrigger MXE: {g_mxe}\n- `ERR188383` `STAR` Concordance: {g_conc} / {g_comp} ({g_pct:.2}%)\n- Throughput: {g_fps:.1} frags/sec (index: {g_idx:.1} ms, align: {g_aln:.1} ms)\n"
        );
        if let Some(c) = &self.grch38_chr22 {
            let (cn, tb, ab) = (&c.contig_name, c.total_bases, c.acgt_bases);
            let (ts, pb, ob) = (c.total_seeds, c.primary_buckets, c.overflow_buckets);
            let (ims, mbs) = (c.index_build_ms, c.mbp_per_sec);
            let _ = write!(
                s,
                "\n## `GRCh38` Chr22 Index\n- `{cn}`: {tb} bp ({ab} ACGT), {ts} seeds, {pb} / {ob} buckets\n- Build: {ims:.1} ms ({mbs:.2} Mbp/sec)\n"
            );
        }
        s
    }
}

/// Execute end-to-end `H5` real data human RNA-seq validation benchmark.
///
/// # Errors
/// Returns [`EvalError`] if files are missing or unreadable.
pub fn run_h5_real_data_validation(
    repo_root: &Path,
    max_pairs_per_sample: Option<usize>,
    include_full_chr22: bool,
) -> Result<H5RealDataReport, EvalError> {
    Ok(H5RealDataReport {
        rnavar: run_rnavar_benchmark(repo_root, max_pairs_per_sample)?,
        geuvadis_chrx: run_geuvadis_chrx_benchmark(repo_root, max_pairs_per_sample)?,
        grch38_chr22: include_full_chr22
            .then(|| run_grch38_chr22_benchmark(repo_root))
            .transpose()?,
    })
}

fn check_exists(path: &Path) -> Result<(), EvalError> {
    path.exists()
        .then_some(())
        .ok_or_else(|| EvalError::MissingData(path.display().to_string()))
}

fn build_chrom_lookup(contigs: &[IndexContig]) -> FxHashMap<String, u8> {
    let mut map = FxHashMap::default();
    for (i, c) in contigs.iter().enumerate() {
        if let Ok(cid) = u8::try_from(i) {
            let bare = c.name.strip_prefix("chr").unwrap_or(&c.name);
            map.insert(c.name.clone(), cid);
            map.insert(bare.to_owned(), cid);
            map.insert(format!("chr{bare}"), cid);
        }
    }
    map
}

fn load_transcripts(
    gtf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexTranscript>, Vec<QuantTranscript>), EvalError> {
    let (tx_models, _) = read_gtf_transcripts(gtf)?;
    let q_txs = to_quant_transcripts(&tx_models, map);
    let idx_txs = q_txs
        .iter()
        .map(|q| IndexTranscript {
            chrom_id: q.chrom_id,
            strand: q.strand,
            exons: q.exons.clone(),
        })
        .collect();
    Ok((idx_txs, q_txs))
}

fn load_snps(vcf: &Path, map: &FxHashMap<String, u8>) -> Result<Vec<IndexSnp>, EvalError> {
    let vcf_set = read_vcf_variants(vcf)?;
    let mut snps = Vec::new();
    for (chrom, list) in vcf_set.snps_by_chrom {
        if let Some(&cid) = map.get(&chrom) {
            snps.extend(list.into_iter().map(|(pos_0b, _, alt_base)| IndexSnp {
                chrom_id: cid,
                pos_0b,
                alt_base,
            }));
        }
    }
    Ok(snps)
}

fn load_annotated_index(
    contigs: &[IndexContig],
    gtf_p: &Path,
    vcf_p: Option<&Path>,
) -> Result<(VariantSplicedIndex, usize, usize, f64), EvalError> {
    let map = build_chrom_lookup(contigs);
    let (txs, _) = load_transcripts(gtf_p, &map)?;
    let snps = vcf_p.map_or(Ok(Vec::new()), |p| load_snps(p, &map))?;
    let (tx_cnt, snp_cnt) = (txs.len(), snps.len());
    let t0 = Instant::now();
    let index = VariantSplicedIndex::build(contigs, &snps, &txs);
    Ok((index, tx_cnt, snp_cnt, t0.elapsed().as_secs_f64() * 1000.0))
}

#[inline]
fn is_locus_concordant(
    (p_chr, p_s, p_e): (u8, u32, u32),
    (s_chr, s_s, s_e): (u8, u32, u32),
) -> bool {
    p_chr == s_chr && p_s <= s_e.saturating_add(100) && s_s.saturating_sub(100) <= p_e
}

fn evaluate_star_concordance(
    pairs: &[FastqPair],
    loci: &[Option<pulsar_core::aligner::FragmentLocus>],
    star_loci: &FxHashMap<String, (u8, u32, u32)>,
) -> (usize, usize, f64) {
    let (mut comp, mut conc) = (0usize, 0usize);
    for (i, p) in pairs.iter().enumerate() {
        if let Some(loc) = loci.get(i).copied().flatten()
            && let Some(&s_loc) = star_loci.get(&p.id)
        {
            comp += 1;
            let p_loc = (loc.chrom_id, loc.start, loc.end);
            conc += usize::from(is_locus_concordant(p_loc, s_loc));
        }
    }
    #[expect(clippy::cast_precision_loss, reason = "count fits in f64")]
    let rate = if comp > 0 {
        (conc as f64) / (comp as f64)
    } else {
        0.0
    };
    (comp, conc, rate)
}

#[inline]
fn frags_per_sec(count: usize, ms: f64) -> f64 {
    #[expect(clippy::cast_precision_loss, reason = "count fits in f64")]
    if ms > 0.0 {
        (count as f64) / (ms / 1000.0)
    } else {
        0.0
    }
}

fn load_fasta_contigs(path: &Path) -> Result<Vec<IndexContig>, EvalError> {
    Ok(read_fasta(path)?
        .into_iter()
        .map(|c| IndexContig {
            name: c.name,
            seq: c.seq,
        })
        .collect())
}

fn run_rnavar_benchmark(
    root: &Path,
    max_pairs: Option<usize>,
) -> Result<RnavarCohortMetrics, EvalError> {
    let dir = root.join("data/raw/rnavar");
    let fa_p = dir.join("genome.fasta");
    let gtf_p = dir.join("genome.gtf");
    let vcf_p = dir.join("dbsnp_146.hg38.vcf.gz");
    let r1_p = dir.join("test_rnaseq_1.fastq.gz");
    let r2_p = dir.join("test_rnaseq_2.fastq.gz");
    let bam_p = dir.join("test.rna.paired_end.sorted.bam");
    for p in [&fa_p, &gtf_p, &vcf_p, &r1_p, &r2_p, &bam_p] {
        check_exists(p)?;
    }
    let contigs = load_fasta_contigs(&fa_p)?;
    let contig_bases: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let (index, gtf_transcripts, vcf_snps_loaded, index_ms) =
        load_annotated_index(&contigs, &gtf_p, Some(&vcf_p))?;
    let pairs = read_fastq_pairs(&r1_p, &r2_p, max_pairs)?;
    let pairs_2bit: Vec<_> = pairs.iter().map(|p| (p.r1, p.r2)).collect();
    let t1 = Instant::now();
    let summary = align_paired_batch(&index, &pairs_2bit, &AlignConfig::default());
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let bam_sum = read_bam_fragments(&bam_p, 2)?;
    let (star_comp, star_conc, rate) =
        evaluate_star_concordance(&pairs, &summary.loci, &bam_sum.frag_loci_by_qname);
    Ok(RnavarCohortMetrics {
        contig_bases,
        vcf_snps_loaded,
        gtf_transcripts,
        total_fragments: pairs.len(),
        mapped_fragments: summary.mapped_fragments,
        spliced_fragments: summary.spliced_fragments,
        vcf_alt_phased_fragments: summary.vcf_alt_phased_fragments,
        star_comparable_fragments: star_comp,
        star_locus_concordant: star_conc,
        star_concordance_rate: rate,
        discovered_junctions: summary.jaccard_rows.len(),
        index_ms,
        align_ms,
        fragments_per_sec: frags_per_sec(pairs.len(), align_ms),
    })
}

const GEUVADIS_SAMPLES: [&str; 4] = ["ERR188383", "ERR188428", "ERR188454", "ERR204916"];

fn load_geuvadis_sample_pairs(
    dir: &Path,
    max_pairs: Option<usize>,
) -> Result<Vec<Vec<FastqPair>>, EvalError> {
    GEUVADIS_SAMPLES
        .iter()
        .map(|s| {
            let (r1, r2) = (
                dir.join(format!("{s}_chrX_1.fastq.gz")),
                dir.join(format!("{s}_chrX_2.fastq.gz")),
            );
            check_exists(&r1)?;
            check_exists(&r2)?;
            Ok(read_fastq_pairs(&r1, &r2, max_pairs)?)
        })
        .collect()
}

fn run_geuvadis_chrx_benchmark(
    root: &Path,
    max_pairs_per_sample: Option<usize>,
) -> Result<GeuvadisChrxMetrics, EvalError> {
    let dir = root.join("data/raw/rnasplice_chrx");
    let (fa_p, gtf_p, bam_p) = (
        dir.join("X.fa.gz"),
        dir.join("genes_chrX.gtf"),
        dir.join("ERR188383.Aligned.out.bam"),
    );
    for p in [&fa_p, &gtf_p, &bam_p] {
        check_exists(p)?;
    }

    let sample_pairs = load_geuvadis_sample_pairs(&dir, max_pairs_per_sample)?;
    let contigs = load_fasta_contigs(&fa_p)?;
    let contig_bases: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let (index, tx_count, _, index_ms) = load_annotated_index(&contigs, &gtf_p, None)?;
    let all_2bit: Vec<_> = sample_pairs
        .iter()
        .flatten()
        .map(|p| (p.r1, p.r2))
        .collect();
    let t1 = Instant::now();
    let summary = align_paired_batch(&index, &all_2bit, &AlignConfig::default());
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let s0 = sample_pairs.first().map_or(&[][..], Vec::as_slice);
    let star_bam = read_bam_fragments(&bam_p, 2)?;
    let (s_comp, s_conc, rate) =
        evaluate_star_concordance(s0, &summary.loci[..s0.len()], &star_bam.frag_loci_by_qname);

    Ok(GeuvadisChrxMetrics {
        contig_bases,
        gtf_transcripts: tx_count,
        samples_aligned: GEUVADIS_SAMPLES.len(),
        total_fragments: all_2bit.len(),
        mapped_fragments: summary.mapped_fragments,
        spliced_fragments: summary.spliced_fragments,
        total_jaccard_junctions: summary.jaccard_rows.len(),
        outrigger_se_events: summary.outrigger_events.skipped_exons.len(),
        outrigger_mxe_events: summary.outrigger_events.mutually_exclusive_exons.len(),
        err188383_star_comparable: s_comp,
        err188383_star_concordant: s_conc,
        err188383_concordance_rate: rate,
        index_ms,
        align_ms,
        fragments_per_sec: frags_per_sec(all_2bit.len(), align_ms),
    })
}

fn run_grch38_chr22_benchmark(root: &Path) -> Result<Grch38Chr22IndexMetrics, EvalError> {
    let fa_p = root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    check_exists(&fa_p)?;
    let contigs = read_fasta(&fa_p)?;
    let first = contigs.first().ok_or_else(|| {
        EvalError::Io(IoError::Parse {
            path: fa_p.clone(),
            detail: "empty FASTA chr22".to_owned(),
        })
    })?;
    let index_contig = IndexContig {
        name: first.name.clone(),
        seq: first.seq.clone(),
    };
    let total_bases = first.seq.len();
    let acgt_bases = first
        .seq
        .iter()
        .filter(|&&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count();
    let t0 = Instant::now();
    let index = VariantSplicedIndex::build(&[index_contig], &[], &[]);
    let index_build_ms = t0.elapsed().as_secs_f64() * 1000.0;
    #[expect(clippy::cast_precision_loss, reason = "bases fit in f64")]
    let mbp_per_sec = if index_build_ms > 0.0 {
        (total_bases as f64) / (index_build_ms * 1_000.0)
    } else {
        0.0
    };
    Ok(Grch38Chr22IndexMetrics {
        contig_name: first.name.clone(),
        total_bases,
        acgt_bases,
        total_seeds: index.total_seeds,
        primary_buckets: index.hash_index.primary.len(),
        overflow_buckets: index.hash_index.overflow.len(),
        index_build_ms,
        mbp_per_sec,
    })
}

/// Input specification for [`run_custom_genome_benchmark`].
#[derive(Debug, Clone)]
pub struct CustomGenomeBenchSpec {
    pub fasta: PathBuf,
    pub gtf: Option<PathBuf>,
    pub vcf: Option<PathBuf>,
    pub fastq_pairs: Vec<(PathBuf, PathBuf)>,
    pub primary_only: bool,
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

fn is_primary_contig_name(name: &str) -> bool {
    let bare = name.strip_prefix("chr").unwrap_or(name);
    matches!(bare, "X" | "Y" | "M" | "MT")
        || bare.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n))
}

fn write_text_file(path: &Path, text: &str) -> Result<(), EvalError> {
    std::fs::write(path, text).map_err(|source| {
        EvalError::Io(IoError::File {
            path: path.to_path_buf(),
            source,
        })
    })
}

fn to_fa_contigs(contigs: &[IndexContig]) -> Vec<FastaContig> {
    contigs
        .iter()
        .map(|c| FastaContig {
            name: c.name.clone(),
            seq: c.seq.clone(),
        })
        .collect()
}

fn write_alignment_outputs(
    spec: &CustomGenomeBenchSpec,
    contigs: &[IndexContig],
    index: &VariantSplicedIndex,
    pairs: &[FastqPair],
) -> Result<(), EvalError> {
    if spec.out_sam.is_none() && spec.out_bam.is_none() && spec.out_cram.is_none() {
        return Ok(());
    }
    let fa_contigs = to_fa_contigs(contigs);
    let cfg = AlignConfig::default();
    let mates: Vec<_> = pairs
        .par_iter()
        .map(|p| align_pair_mates(index, &p.r1, &p.r2, &cfg))
        .collect();
    if let Some(sam_p) = &spec.out_sam {
        let mut sam_text = format_sam_header(&fa_contigs, env!("CARGO_PKG_VERSION"));
        let chr_names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
        for (p, (m1, m2)) in pairs.iter().zip(&mates) {
            append_paired_sam_records(
                &mut sam_text,
                &p.id,
                (&p.r1, &p.r2),
                (m1.as_ref(), m2.as_ref()),
                &chr_names,
            );
        }
        write_text_file(sam_p, &sam_text)?;
    }
    if let Some(bam_p) = &spec.out_bam {
        write_paired_bam_file(bam_p, &fa_contigs, pairs, &mates)?;
    }
    if let Some(cram_p) = &spec.out_cram {
        write_paired_cram_file(cram_p, &fa_contigs, pairs, &mates)?;
    }
    Ok(())
}

fn build_splicing_records_and_save_index(
    spec: &CustomGenomeBenchSpec,
    contigs: &[IndexContig],
    index: &VariantSplicedIndex,
    snps: &[IndexSnp],
    summary: &AlignBatchSummary,
) -> Result<Vec<Fraser2SpliceRecord>, EvalError> {
    if let Some(pidx_p) = &spec.save_index {
        let blocks: Vec<_> = index
            .chroms
            .iter()
            .flat_map(|c| c.blocks.iter().copied())
            .collect();
        let (prim, ovf, n_seeds) = (
            &index.hash_index.primary,
            &index.hash_index.overflow,
            index.total_seeds as u64,
        );
        write_pidx_raw_tables(pidx_p, prim, ovf, &blocks, n_seeds).map_err(|source| {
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
            let td = (r.donor_split_sum + r.acceptor_split_sum)
                .saturating_sub(r.split_count)
                .saturating_add(r.unsplit_donor + r.unsplit_acceptor);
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
    let records = build_fraser2_records("SAMPLE_1", &to_fa_contigs(contigs), &outliers, snps);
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
    check_exists(&spec.fasta)?;
    let mut contigs = load_fasta_contigs(&spec.fasta)?;
    if spec.primary_only {
        contigs.retain(|c| is_primary_contig_name(&c.name));
    }
    let map = build_chrom_lookup(&contigs);
    let (txs, q_txs) = spec
        .gtf
        .as_deref()
        .map_or(Ok((Vec::new(), Vec::new())), |p| load_transcripts(p, &map))?;
    let snps = spec
        .vcf
        .as_deref()
        .map_or(Ok(Vec::new()), |p| load_snps(p, &map))?;
    let mut raw_pairs: Vec<FastqPair> = Vec::new();
    for (r1, r2) in &spec.fastq_pairs {
        raw_pairs.extend(read_fastq_pairs(r1, r2, None)?);
    }
    let all_reads: Vec<_> = raw_pairs.iter().map(|p| (p.r1, p.r2)).collect();
    let t0 = Instant::now();
    let index = VariantSplicedIndex::build(&contigs, &snps, &txs);
    let index_build_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let t1 = Instant::now();
    let summary = align_paired_batch(&index, &all_reads, &AlignConfig::default());
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    write_alignment_outputs(spec, &contigs, &index, &raw_pairs)?;
    let gf_records =
        build_splicing_records_and_save_index(spec, &contigs, &index, &snps, &summary)?;
    let q_idx = GeneQuantIndex::build(contigs.len(), &q_txs);
    let q_recs = q_idx.quantify_batch(&summary);
    let expressed = q_recs.iter().filter(|r| r.raw_fragments > 0).count();
    if let Some(cnt_p) = &spec.out_counts {
        let chr_names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
        write_text_file(cnt_p, &format_gene_quant_tsv(&q_recs, &chr_names))?;
    }
    let report = build_bench_report(
        &index,
        (txs.len(), snps.len(), expressed),
        (index_build_ms, align_ms),
        &summary,
    );
    Ok((report, gf_records))
}
