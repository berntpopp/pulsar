//! Real Human Long-Read Native VCF-Free RNA Phasing, `ADAR` `A-to-I` Editing & `ASJ`/`ASE` validation (`H8`).

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{AlignConfig, VariantSplicedIndex, align_long_batch_with_phasing};
use pulsar_core::phasing::PhasingConfig;
use pulsar_io::clinical_prioritizer::prioritize_clinical_rna_outliers;
use pulsar_io::fasta::FastaContig;
use pulsar_io::fastq::read_long_fastq;
use serde::{Deserialize, Serialize};

use crate::long_read::{load_bench_contigs, load_mapped_gtf};
use crate::real_data::EvalError;

/// Per-cohort native VCF-free RNA phasing, `ADAR` `A-to-I`, and `ASJ`/`ASE` summary (`H8`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H8CohortPhasingMetrics {
    pub cohort_id: String,
    pub protocol: String,
    pub total_reads: usize,
    pub mapped_reads: usize,
    pub germline_het_snps: usize,
    pub phased_indels: usize,
    pub rna_edit_atoi_sites: usize,
    pub rna_edit_ctou_sites: usize,
    pub phase_sets: usize,
    pub max_phase_set_span_bp: u32,
    pub max_phase_set_snps: usize,
    pub phased_reads: usize,
    pub asj_junctions: usize,
    pub cis_asj_count: usize,
    pub ase_driven_count: usize,
    pub snapped_junctions: usize,
    pub rescued_softclips: usize,
    pub recovered_microexons: usize,
    pub circ_rnas: usize,
    pub clinical_candidates: usize,
    pub total_ms: f64,
}

/// Complete `H8` Native VCF-Free RNA Phasing, `A-to-I` Editing & `ASJ`/`ASE` report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct H8NativePhasingReport {
    pub contig_name: String,
    pub contig_bases: usize,
    pub cohorts: Vec<H8CohortPhasingMetrics>,
    pub total_germline_het_snps: usize,
    pub total_phased_indels: usize,
    pub total_rna_edit_atoi: usize,
    pub total_phase_sets: usize,
    pub total_phased_reads: usize,
    pub total_asj_junctions: usize,
    pub total_snapped_junctions: usize,
    pub total_rescued_softclips: usize,
    pub total_clinical_candidates: usize,
    pub pass: bool,
}

const H8_SPECS: [(&str, &str, &[&str], u32); 3] = [
    (
        "K562_combined_ONT",
        "ONT directcDNA + directRNA",
        &[
            "K562_directcDNA_replicate4.fastq.gz",
            "K562_directRNA_replicate6.fastq.gz",
        ],
        4,
    ),
    (
        "MCF7_combined_ONT",
        "ONT directcDNA + directRNA",
        &[
            "MCF7_directcDNA_replicate1.fastq.gz",
            "MCF7_directRNA_replicate4.fastq.gz",
        ],
        3,
    ),
    (
        "PacBio_IsoSeq_Alz_CCS",
        "PacBio HiFi (CCS)",
        &["alz.ccs.fastq.gz"],
        2,
    ),
];

/// Run the `H8` Native VCF-Free RNA Phasing, `ADAR` `A-to-I` Editing & `ASJ`/`ASE` validation.
///
/// # Errors
/// Returns [`EvalError`] if the `chr22` FASTA or `nanoseq` files are missing or unreadable.
pub fn run_h8_native_phasing_validation(
    repo_root: &Path,
    max_reads_per_file: Option<usize>,
) -> Result<H8NativePhasingReport, EvalError> {
    let fa_path =
        repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    let gtf_path = repo_root.join("data/raw/nanoseq/chr22_1-17500000.gtf");
    let (contigs, cname_map) = load_bench_contigs(&fa_path, true)?;
    let first = contigs
        .first()
        .ok_or_else(|| EvalError::MissingData("empty chr22 FASTA".to_owned()))?;
    let contig_name = first.name.clone();
    let contig_bases = first.seq.len();
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let index = VariantSplicedIndex::build(&contigs, &[], &txs);

    let fa_contigs: Vec<FastaContig> = contigs
        .iter()
        .map(|c| FastaContig {
            name: c.name.clone(),
            seq: c.seq.clone(),
        })
        .collect();
    let mut cohorts = Vec::with_capacity(H8_SPECS.len());
    for (cid, proto, files, min_dp) in H8_SPECS {
        let m = eval_h8_cohort(
            repo_root,
            (&index, &fa_contigs),
            (cid, proto),
            files,
            (max_reads_per_file, min_dp),
        )?;
        cohorts.push(m);
    }
    let total_germline_het_snps = cohorts.iter().map(|c| c.germline_het_snps).sum();
    let total_phased_indels = cohorts.iter().map(|c| c.phased_indels).sum();
    let total_rna_edit_atoi = cohorts.iter().map(|c| c.rna_edit_atoi_sites).sum();
    let total_phase_sets = cohorts.iter().map(|c| c.phase_sets).sum();
    let total_phased_reads = cohorts.iter().map(|c| c.phased_reads).sum();
    let total_asj_junctions = cohorts.iter().map(|c| c.asj_junctions).sum();
    let total_snapped_junctions = cohorts.iter().map(|c| c.snapped_junctions).sum();
    let total_rescued_softclips = cohorts.iter().map(|c| c.rescued_softclips).sum();
    let total_clinical_candidates = cohorts.iter().map(|c| c.clinical_candidates).sum();
    let pass = total_germline_het_snps >= 5 && total_phase_sets >= 1 && total_phased_reads >= 10;
    Ok(H8NativePhasingReport {
        contig_name,
        contig_bases,
        cohorts,
        total_germline_het_snps,
        total_phased_indels,
        total_rna_edit_atoi,
        total_phase_sets,
        total_phased_reads,
        total_asj_junctions,
        total_snapped_junctions,
        total_rescued_softclips,
        total_clinical_candidates,
        pass,
    })
}

fn eval_h8_cohort(
    repo_root: &Path,
    (index, fa_contigs): (&VariantSplicedIndex, &[FastaContig]),
    meta: (&str, &str),
    files: &[&str],
    (max_reads, min_depth): (Option<usize>, u32),
) -> Result<H8CohortPhasingMetrics, EvalError> {
    let (cohort_id, protocol) = meta;
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    for f in files {
        let p = repo_root.join("data/raw/nanoseq").join(f);
        if !p.exists() {
            continue;
        }
        for r in read_long_fastq(&p, max_reads)? {
            seqs.push(r.seq);
        }
    }
    let pcfg = PhasingConfig {
        min_depth,
        min_alt_count: if min_depth <= 2 { 1 } else { 2 },
        ..PhasingConfig::default()
    };
    let t0 = Instant::now();
    let (summary, ph) = align_long_batch_with_phasing(index, &seqs, &AlignConfig::default(), &pcfg);
    let total_ms = t0.elapsed().as_secs_f64() * 1_000.0;
    let clin = prioritize_clinical_rna_outliers(cohort_id, fa_contigs, &ph, &ph.refine_report);
    let max_phase_set_span_bp = ph
        .phase_sets
        .iter()
        .map(|ps| ps.genomic_span_bp)
        .max()
        .unwrap_or(0);
    let max_phase_set_snps = ph
        .phase_sets
        .iter()
        .map(|ps| ps.num_snps)
        .max()
        .unwrap_or(0);
    Ok(H8CohortPhasingMetrics {
        cohort_id: cohort_id.to_owned(),
        protocol: protocol.to_owned(),
        total_reads: seqs.len(),
        mapped_reads: summary.mapped_fragments,
        germline_het_snps: ph.germline_het_count,
        phased_indels: ph.indels.len(),
        rna_edit_atoi_sites: ph.rna_edit_atoi_count,
        rna_edit_ctou_sites: ph.rna_edit_ctou_count,
        phase_sets: ph.phase_sets.len(),
        max_phase_set_span_bp,
        max_phase_set_snps,
        phased_reads: ph.phased_reads,
        asj_junctions: ph.asj_rows.len(),
        cis_asj_count: ph.cis_asj_count,
        ase_driven_count: ph.ase_driven_count,
        snapped_junctions: ph.refine_report.snapped_junctions,
        rescued_softclips: ph.refine_report.rescued_softclip_overhangs,
        recovered_microexons: ph.refine_report.recovered_microexons,
        circ_rnas: ph.refine_report.circ_rnas.len(),
        clinical_candidates: clin.candidates.len(),
        total_ms,
    })
}

impl H8NativePhasingReport {
    /// Render a Markdown summary table for `results/H8_native_rna_phasing.md`.
    #[must_use]
    pub fn markdown_summary(&self) -> String {
        let mut s = String::with_capacity(2_048);
        let verd = if self.pass { "PASS" } else { "FAIL" };
        let _ = writeln!(
            s,
            "## H8 — Native VCF-Free RNA-seq Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass`/`ESPRESSO_C` Refinement, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE`\n"
        );
        let _ = writeln!(
            s,
            "- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `{}` germline het SNPs, `{}` phased indels/MNPs, `{}` `ADAR` `A-to-I` sites, `{}` multi-SNP Phase Sets (`PS`), `{}` phased reads, `{}` snapped junctions, `{}` `1.1-pass` rescued soft-clips, `{}` phased `ASJ` splice junctions (`{}` clinical `AutoPVS1`/`GeneFoundry` candidates) — **{}**\n",
            self.total_germline_het_snps,
            self.total_phased_indels,
            self.total_rna_edit_atoi,
            self.total_phase_sets,
            self.total_phased_reads,
            self.total_snapped_junctions,
            self.total_rescued_softclips,
            self.total_asj_junctions,
            self.total_clinical_candidates,
            verd
        );
        let _ = writeln!(
            s,
            "| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |"
        );
        let _ = writeln!(s, "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
        for c in &self.cohorts {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({}) | {} ({}) | {} / {} | {} | {} bp ({}) | {} | {} / {} | {} ({} / {}) | {:.2} |",
                c.cohort_id,
                c.protocol,
                c.total_reads,
                c.mapped_reads,
                c.germline_het_snps,
                c.phased_indels,
                c.rna_edit_atoi_sites,
                c.rna_edit_ctou_sites,
                c.phase_sets,
                c.max_phase_set_span_bp,
                c.max_phase_set_snps,
                c.phased_reads,
                c.snapped_junctions,
                c.rescued_softclips,
                c.asj_junctions,
                c.cis_asj_count,
                c.ase_driven_count,
                c.total_ms
            );
        }
        s
    }
}
