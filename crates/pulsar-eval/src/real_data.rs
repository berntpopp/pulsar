//! End-to-end real human RNA-seq + `VCF` + Intron-Jaccard cohort validation (`H5`).
//!
//! Validates `GIAB` `GM12878` `rnavar` (`FASTQ` + `VCF` + `STAR` `BAM` locus & junction agreement)
//! and `Geuvadis` `chrX_subset` 4-sample cohort with inline Intron-Jaccard and `Outrigger` tensors,
//! plus optional Ensembl `GRCh38` chromosome 22 index benchmark.

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexLimitError, IndexSnp, IndexTranscript, VariantSplicedIndex,
    align_paired_batch,
};
use pulsar_core::quant::QuantTranscript;
use pulsar_core::splicing::{FragmentObservation, Fraser2JaccardRow};
use pulsar_io::bam_min::read_bam_fragments;
use pulsar_io::error::IoError;
use pulsar_io::fasta::read_fasta;
use pulsar_io::fastq::{FastqPair, read_fastq_pairs};
use pulsar_io::gtf::{read_gtf_transcripts, to_quant_transcripts};
use pulsar_io::vcf::read_vcf_variants;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::custom_bench::{
    CustomGenomeBenchReport, CustomGenomeBenchSpec, run_custom_genome_benchmark,
};
use crate::truth_eval::{
    JunctionSetComparison, LocusAgreementMetrics, compute_junction_set_comparison,
    compute_locus_agreement,
};

/// Error during `H5` real data evaluation.
#[derive(Debug, thiserror::Error)]
pub enum EvalError {
    #[error("I/O error: {0}")]
    Io(#[from] IoError),
    #[error("missing dataset at {0}")]
    MissingData(String),
    #[error("index limit exceeded: {0}")]
    IndexLimit(#[from] IndexLimitError),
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
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub discordant_loci: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub locus_agreement_tol100bp_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub star_comparable_fragments: usize,
    pub star_locus_concordant: usize,
    pub star_concordance_rate: f64,
    pub discovered_junctions: usize,
    pub oracle_unique_junctions: usize,
    pub exact_junction_matches: usize,
    pub exact_junction_precision: f64,
    pub exact_junction_recall: f64,
    pub exact_junction_f1: f64,
    pub relaxed_tol10bp_matches: usize,
    pub relaxed_tol10bp_precision: f64,
    pub relaxed_tol10bp_recall: f64,
    pub relaxed_tol10bp_f1: f64,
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
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub discordant_loci: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub locus_agreement_tol100bp_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub err188383_star_comparable: usize,
    pub err188383_star_concordant: usize,
    pub err188383_concordance_rate: f64,
    pub oracle_unique_junctions: usize,
    pub exact_junction_matches: usize,
    pub exact_junction_precision: f64,
    pub exact_junction_recall: f64,
    pub exact_junction_f1: f64,
    pub relaxed_tol10bp_matches: usize,
    pub relaxed_tol10bp_precision: f64,
    pub relaxed_tol10bp_recall: f64,
    pub relaxed_tol10bp_f1: f64,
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
    pub pass: bool,
}

impl H5RealDataReport {
    /// Generate a structured Markdown summary report.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(1_024);
        let (r, g) = (&self.rnavar, &self.geuvadis_chrx);
        let _ = write!(
            s,
            "# PULSAR `H5` Real Data Report\n\n\
             ## `GIAB` `GM12878` `rnavar`\n\
             - Bases: {}, SNPs: {}, GTFs: {}, Frags: {} (mapped: {}, spliced: {}, phased ALT: {})\n\
             - `STAR` Locus Agreement (`±100 bp`): {} / {} ({:.2}% both, {:.2}% union, {:.2}% exact `0 bp`), Exact SJ F1: {:.2}%, {:.1} frags/sec\n\n\
             ## `Geuvadis` `chrX_subset` Cohort\n\
             - Samples: {}, Frags: {} (mapped: {}, spliced: {}), Intron-Jaccard junctions: {}, Outrigger SE/MXE: {}/{}\n\
             - `ERR188383` `STAR` Locus Agreement (`±100 bp`): {} / {} ({:.2}% both, {:.2}% union, {:.2}% exact `0 bp`), Exact SJ F1: {:.2}%, {:.1} frags/sec\n",
            r.contig_bases,
            r.vcf_snps_loaded,
            r.gtf_transcripts,
            r.total_fragments,
            r.mapped_fragments,
            r.spliced_fragments,
            r.vcf_alt_phased_fragments,
            r.star_locus_concordant,
            r.both_mapped,
            r.locus_agreement_tol100bp_pct,
            r.agree_among_union_mapped_pct,
            r.exact_boundary_agreement_pct,
            r.exact_junction_f1 * 100.0,
            r.fragments_per_sec,
            g.samples_aligned,
            g.total_fragments,
            g.mapped_fragments,
            g.spliced_fragments,
            g.total_jaccard_junctions,
            g.outrigger_se_events,
            g.outrigger_mxe_events,
            g.err188383_star_concordant,
            g.both_mapped,
            g.locus_agreement_tol100bp_pct,
            g.agree_among_union_mapped_pct,
            g.exact_boundary_agreement_pct,
            g.exact_junction_f1 * 100.0,
            g.fragments_per_sec,
        );
        if let Some(c) = &self.grch38_chr22 {
            let _ = write!(
                s,
                "\n## `GRCh38` Chr22 Index\n- `{}`: {} bp ({} ACGT), {} seeds, {} / {} buckets, {:.1} ms ({:.2} Mbp/sec)\n",
                c.contig_name,
                c.total_bases,
                c.acgt_bases,
                c.total_seeds,
                c.primary_buckets,
                c.overflow_buckets,
                c.index_build_ms,
                c.mbp_per_sec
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
    let rnavar = run_rnavar_benchmark(repo_root, max_pairs_per_sample)?;
    let geuvadis_chrx = run_geuvadis_chrx_benchmark(repo_root, max_pairs_per_sample)?;
    let grch38_chr22 = include_full_chr22
        .then(|| run_grch38_chr22_benchmark(repo_root))
        .transpose()?;
    let pass = rnavar.agree_among_union_mapped_pct >= 80.0
        && rnavar.exact_junction_precision >= 0.80
        && geuvadis_chrx.agree_among_union_mapped_pct >= 85.0
        && geuvadis_chrx.exact_junction_f1 >= 0.70
        && geuvadis_chrx.total_jaccard_junctions > 0;
    Ok(H5RealDataReport {
        rnavar,
        geuvadis_chrx,
        grch38_chr22,
        pass,
    })
}

/// Return true if `name` is a primary chromosome contig (excluding alt/random/unplaced/decoy/HLA/EBV).
#[must_use]
pub fn is_primary_contig_name(name: &str) -> bool {
    !name.contains('_')
        && !name.starts_with("HLA-")
        && !name.starts_with("chrEBV")
        && !name.starts_with("EBV")
}

pub(crate) fn check_exists(path: &Path) -> Result<(), EvalError> {
    path.exists()
        .then_some(())
        .ok_or_else(|| EvalError::MissingData(path.display().to_string()))
}

/// Build a chromosome name lookup table mapping both `chrN` and bare `N` to `chrom_id`.
#[must_use]
pub fn build_chrom_lookup(contigs: &[IndexContig]) -> FxHashMap<String, u8> {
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

/// Load FASTA contigs (optionally restricted to primary chromosomes) and their name-to-id map.
///
/// # Errors
/// Returns [`EvalError`] if the FASTA cannot be read.
pub fn load_bench_contigs(
    fasta: &Path,
    primary_only: bool,
) -> Result<(Vec<IndexContig>, FxHashMap<String, u8>), EvalError> {
    let mut contigs = load_fasta_contigs(fasta)?;
    if primary_only {
        contigs.retain(|c| is_primary_contig_name(&c.name));
    }
    let cname_map = build_chrom_lookup(&contigs);
    Ok((contigs, cname_map))
}

/// Load GTF transcripts mapped onto `map` as both [`IndexTranscript`] and [`QuantTranscript`].
///
/// # Errors
/// Returns [`EvalError`] if the GTF cannot be read.
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn load_transcripts(
    gtf: &Path,
    map: &FxHashMap<String, u8>,
) -> Result<(Vec<IndexTranscript>, Vec<QuantTranscript>), EvalError> {
    let tx_models = read_gtf_transcripts(gtf)?;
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

/// Load GTF transcripts mapped onto `cname_map` as [`IndexTranscript`]s.
///
/// # Errors
/// Returns [`EvalError`] if the GTF cannot be read.
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn load_mapped_gtf(
    gtf_path: &Path,
    cname_map: &FxHashMap<String, u8>,
) -> Result<Vec<IndexTranscript>, EvalError> {
    load_transcripts(gtf_path, cname_map).map(|(txs, _)| txs)
}

/// Load VCF biallelic SNPs mapped onto `map` as [`IndexSnp`]s.
///
/// # Errors
/// Returns [`EvalError`] if the VCF cannot be read.
#[expect(clippy::implicit_hasher, clippy::print_stderr, reason = "VCF loader")]
pub fn load_snps(vcf: &Path, map: &FxHashMap<String, u8>) -> Result<Vec<IndexSnp>, EvalError> {
    let vcf_set = read_vcf_variants(vcf)?;
    let has_vcf_chroms = !vcf_set.snps_by_chrom.is_empty();
    let mut snps = Vec::new();
    for (chrom, list) in vcf_set.snps_by_chrom {
        if let Some(&cid) = map.get(&chrom) {
            let hom = vcf_set.hom_alt_by_chrom.get(&chrom);
            snps.extend(list.into_iter().map(|(pos_0b, _, alt)| {
                let flag = if hom.is_some_and(|v| v.binary_search(&pos_0b).is_ok()) {
                    pulsar_core::aligner::HOM_ALT_FLAG
                } else {
                    0
                };
                IndexSnp {
                    chrom_id: cid,
                    pos_0b,
                    alt_base: alt | flag,
                }
            }));
        }
    }
    if has_vcf_chroms && snps.is_empty() {
        eprintln!("warning: VCF {} had 0 matched FASTA contigs", vcf.display());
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
    let index = VariantSplicedIndex::try_build(contigs, &snps, &txs)?;
    Ok((index, tx_cnt, snp_cnt, t0.elapsed().as_secs_f64() * 1000.0))
}

/// Evaluate PULSAR paired-end locus agreement against a `STAR` oracle BAM (`#7`).
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn evaluate_star_concordance(
    pairs: &[FastqPair],
    loci: &[Option<pulsar_core::aligner::FragmentLocus>],
    star_loci: &FxHashMap<String, (u8, u32, u32)>,
    subsampled_oracle: bool,
) -> LocusAgreementMetrics {
    let iter = pairs
        .iter()
        .enumerate()
        .filter(|(_, p)| !subsampled_oracle || star_loci.contains_key(&p.id))
        .map(|(i, p)| (p.id.as_str(), loci.get(i).copied().flatten()));
    compute_locus_agreement(iter, star_loci, 100)
}

/// Compare PULSAR splice junctions (`Fraser2JaccardRow`) against oracle BAM junctions filtered by `keep_oracle`.
#[must_use]
pub fn compare_junction_sets_filtered(
    jaccard_rows: &[Fraser2JaccardRow],
    oracle_frags: &[FragmentObservation],
    mut keep_oracle: impl FnMut(&pulsar_core::splicing::CandidateJunction) -> bool,
) -> JunctionSetComparison {
    let mut pulsar_set: FxHashSet<(u8, u32, u32)> = FxHashSet::default();
    for r in jaccard_rows {
        if r.split_count > 0 {
            pulsar_set.insert((r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos()));
        }
    }
    let mut oracle_set: FxHashSet<(u8, u32, u32)> = FxHashSet::default();
    for f in oracle_frags {
        for j in &f.junctions {
            if keep_oracle(j) {
                oracle_set.insert((f.chrom_id, j.donor_pos, j.acceptor_pos));
            }
        }
    }
    compute_junction_set_comparison(&pulsar_set, &oracle_set)
}

/// Compare PULSAR short-read splice junctions (`Fraser2JaccardRow`) against `STAR` oracle BAM junctions (`#7`).
#[must_use]
pub fn compare_junction_sets(
    jaccard_rows: &[Fraser2JaccardRow],
    oracle_frags: &[FragmentObservation],
) -> JunctionSetComparison {
    compare_junction_sets_filtered(jaccard_rows, oracle_frags, |j| {
        j.left_anchor >= 5 && j.right_anchor >= 5
    })
}

pub(crate) fn filter_bam_summary_to_sampled_ids<'a>(
    sampled_ids: impl IntoIterator<Item = &'a str>,
    bam: &mut pulsar_io::bam_min::BamFragmentSummary,
) {
    let allowed: FxHashSet<&str> = sampled_ids.into_iter().collect();
    bam.frag_loci_by_qname
        .retain(|qname, _| allowed.contains(qname.as_str()));
    if bam.fragment_qnames.len() == bam.fragments.len() && !bam.fragment_qnames.is_empty() {
        let mut idx = 0usize;
        bam.fragments.retain(|_| {
            let keep = allowed.contains(bam.fragment_qnames[idx].as_str());
            idx += 1;
            keep
        });
        bam.fragment_qnames
            .retain(|qname| allowed.contains(qname.as_str()));
        return;
    }
    let allowed_loci: FxHashSet<(u8, u32, u32)> =
        bam.frag_loci_by_qname.values().copied().collect();
    bam.fragments.retain(|f| {
        let (Some(s), Some(e)) = (
            f.spans.iter().map(|sp| sp.start).min(),
            f.spans.iter().map(|sp| sp.end).max(),
        ) else {
            return false;
        };
        allowed_loci.contains(&(f.chrom_id, s, e))
    });
}

fn filter_bam_for_sampled_pairs(
    index: &VariantSplicedIndex,
    pairs: &[FastqPair],
    subsampled: bool,
    bam: &mut pulsar_io::bam_min::BamFragmentSummary,
) {
    crate::long_read::remap_bam_ref_ids(index, bam);
    if subsampled {
        filter_bam_summary_to_sampled_ids(pairs.iter().map(|p| p.id.as_str()), bam);
    }
}

#[inline]
pub(crate) fn frags_per_sec(count: usize, ms: f64) -> f64 {
    #[expect(clippy::cast_precision_loss, reason = "count fits in f64")]
    if ms > 0.0 {
        (count as f64) / (ms / 1000.0)
    } else {
        0.0
    }
}

pub(crate) fn load_fasta_contigs(path: &Path) -> Result<Vec<IndexContig>, EvalError> {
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
    let (fa_p, gtf_p, vcf_p) = (
        dir.join("genome.fasta"),
        dir.join("genome.gtf"),
        dir.join("dbsnp_146.hg38.vcf.gz"),
    );
    let (r1_p, r2_p, bam_p) = (
        dir.join("test_rnaseq_1.fastq.gz"),
        dir.join("test_rnaseq_2.fastq.gz"),
        dir.join("test.rna.paired_end.sorted.bam"),
    );
    for p in [&fa_p, &gtf_p, &vcf_p, &r1_p, &r2_p, &bam_p] {
        check_exists(p)?;
    }
    let contigs = load_fasta_contigs(&fa_p)?;
    let (index, gtf_transcripts, vcf_snps_loaded, index_ms) =
        load_annotated_index(&contigs, &gtf_p, Some(&vcf_p))?;
    let pairs = read_fastq_pairs(&r1_p, &r2_p, max_pairs)?;
    let pairs_2bit: Vec<_> = pairs.iter().map(|p| (p.r1, p.r2)).collect();
    let t1 = Instant::now();
    let summary = align_paired_batch(&index, &pairs_2bit, &AlignConfig::default());
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let mut bam = read_bam_fragments(&bam_p, 2)?;
    filter_bam_for_sampled_pairs(&index, &pairs, max_pairs.is_some(), &mut bam);
    let loc_m = evaluate_star_concordance(&pairs, &summary.loci, &bam.frag_loci_by_qname, false);
    let junc_m = compare_junction_sets(&summary.jaccard_rows, &bam.fragments);
    Ok(RnavarCohortMetrics {
        contig_bases: contigs.iter().map(|c| c.seq.len()).sum(),
        vcf_snps_loaded,
        gtf_transcripts,
        total_fragments: pairs.len(),
        mapped_fragments: summary.mapped_fragments,
        spliced_fragments: summary.spliced_fragments,
        vcf_alt_phased_fragments: summary.vcf_alt_phased_fragments,
        both_mapped: loc_m.both_mapped,
        pulsar_only_mapped: loc_m.pulsar_only_mapped,
        oracle_only_mapped: loc_m.oracle_only_mapped,
        discordant_loci: loc_m.discordant_loci,
        agree_among_both_mapped_pct: loc_m.agree_among_both_mapped_pct,
        agree_among_union_mapped_pct: loc_m.agree_among_union_mapped_pct,
        locus_agreement_tol100bp_pct: loc_m.locus_agreement_tol100bp_pct,
        exact_boundary_agreement_pct: loc_m.exact_boundary_agreement_pct,
        star_comparable_fragments: loc_m.both_mapped,
        star_locus_concordant: loc_m.concordant_loci,
        star_concordance_rate: loc_m.agree_among_both_mapped_pct / 100.0,
        discovered_junctions: summary.jaccard_rows.len(),
        oracle_unique_junctions: junc_m.oracle_unique_junctions,
        exact_junction_matches: junc_m.exact_junction_matches,
        exact_junction_precision: junc_m.exact_precision,
        exact_junction_recall: junc_m.exact_recall,
        exact_junction_f1: junc_m.exact_f1,
        relaxed_tol10bp_matches: junc_m.relaxed_tol10bp_matches,
        relaxed_tol10bp_precision: junc_m.relaxed_tol10bp_precision,
        relaxed_tol10bp_recall: junc_m.relaxed_tol10bp_recall,
        relaxed_tol10bp_f1: junc_m.relaxed_tol10bp_f1,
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

fn align_geuvadis_cohort(
    index: &VariantSplicedIndex,
    sample_pairs: &[Vec<FastqPair>],
) -> (
    Vec<pulsar_core::aligner::AlignBatchSummary>,
    f64,
    (usize, usize, usize),
) {
    let cfg = AlignConfig::default();
    let t1 = Instant::now();
    let summaries: Vec<_> = sample_pairs
        .iter()
        .map(|pairs| {
            let p2: Vec<_> = pairs.iter().map(|p| (p.r1, p.r2)).collect();
            align_paired_batch(index, &p2, &cfg)
        })
        .collect();
    let align_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let uniq_juncs: FxHashSet<_> = summaries
        .iter()
        .flat_map(|s| s.jaccard_rows.iter().map(|r| r.key))
        .collect();
    let (se_cnt, mxe_cnt) = summaries.iter().fold((0, 0), |(se, mxe), s| {
        (
            se + s.outrigger_events.skipped_exons.len(),
            mxe + s.outrigger_events.mutually_exclusive_exons.len(),
        )
    });
    (summaries, align_ms, (uniq_juncs.len(), se_cnt, mxe_cnt))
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
    check_exists(&fa_p)
        .and(check_exists(&gtf_p))
        .and(check_exists(&bam_p))?;
    let sample_pairs = load_geuvadis_sample_pairs(&dir, max_pairs_per_sample)?;
    let contigs = load_fasta_contigs(&fa_p)?;
    let (index, tx_count, _, index_ms) = load_annotated_index(&contigs, &gtf_p, None)?;
    let (summaries, align_ms, (uniq_j, se_cnt, mxe_cnt)) =
        align_geuvadis_cohort(&index, &sample_pairs);
    let total_fragments: usize = sample_pairs.iter().map(Vec::len).sum();
    let (s0, s0_sum) = (&sample_pairs[0], &summaries[0]);
    let mut star_bam = read_bam_fragments(&bam_p, 2)?;
    filter_bam_for_sampled_pairs(&index, s0, max_pairs_per_sample.is_some(), &mut star_bam);
    // ERR188383.Aligned.out.bam is a 4,000-fragment subsample of the 10,000-fragment FASTQ
    let loc_m = evaluate_star_concordance(s0, &s0_sum.loci, &star_bam.frag_loci_by_qname, true);
    let junc_m = compare_junction_sets(&s0_sum.jaccard_rows, &star_bam.fragments);
    Ok(GeuvadisChrxMetrics {
        contig_bases: contigs.iter().map(|c| c.seq.len()).sum(),
        gtf_transcripts: tx_count,
        samples_aligned: GEUVADIS_SAMPLES.len(),
        total_fragments,
        mapped_fragments: summaries.iter().map(|s| s.mapped_fragments).sum(),
        spliced_fragments: summaries.iter().map(|s| s.spliced_fragments).sum(),
        total_jaccard_junctions: uniq_j,
        outrigger_se_events: se_cnt,
        outrigger_mxe_events: mxe_cnt,
        both_mapped: loc_m.both_mapped,
        pulsar_only_mapped: loc_m.pulsar_only_mapped,
        oracle_only_mapped: loc_m.oracle_only_mapped,
        discordant_loci: loc_m.discordant_loci,
        agree_among_both_mapped_pct: loc_m.agree_among_both_mapped_pct,
        agree_among_union_mapped_pct: loc_m.agree_among_union_mapped_pct,
        locus_agreement_tol100bp_pct: loc_m.locus_agreement_tol100bp_pct,
        exact_boundary_agreement_pct: loc_m.exact_boundary_agreement_pct,
        err188383_star_comparable: loc_m.both_mapped,
        err188383_star_concordant: loc_m.concordant_loci,
        err188383_concordance_rate: loc_m.agree_among_both_mapped_pct / 100.0,
        oracle_unique_junctions: junc_m.oracle_unique_junctions,
        exact_junction_matches: junc_m.exact_junction_matches,
        exact_junction_precision: junc_m.exact_precision,
        exact_junction_recall: junc_m.exact_recall,
        exact_junction_f1: junc_m.exact_f1,
        relaxed_tol10bp_matches: junc_m.relaxed_tol10bp_matches,
        relaxed_tol10bp_precision: junc_m.relaxed_tol10bp_precision,
        relaxed_tol10bp_recall: junc_m.relaxed_tol10bp_recall,
        relaxed_tol10bp_f1: junc_m.relaxed_tol10bp_f1,
        index_ms,
        align_ms,
        fragments_per_sec: frags_per_sec(total_fragments, align_ms),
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
    let total_bases = first.seq.len();
    let acgt_bases = first
        .seq
        .iter()
        .filter(|&&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count();
    let t0 = Instant::now();
    let index = VariantSplicedIndex::try_build(
        &[IndexContig {
            name: first.name.clone(),
            seq: first.seq.clone(),
        }],
        &[],
        &[],
    )?;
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
