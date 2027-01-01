//! Real Human Long-Read Native VCF-Free RNA Phasing, `ADAR` `A-to-I` Editing & `ASJ`/`ASE` validation (`H8`).

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use pulsar_core::aligner::{
    AlignBatchSummary, AlignConfig, FragmentLocus, VariantSplicedIndex,
    align_long_batch_with_phasing, align_long_read,
};
use pulsar_core::aligner_long_summary::summarize_long_alignments;
use pulsar_core::config::{PulsarConfig, PulsarPreset};
use pulsar_core::phasing::{
    AsjClass, FlatQualBins, NativePhasingReport, PhasingConfig, exonic_spans,
    phase_long_alignments_store_with_quals,
};
use pulsar_core::splice_refine::refine_long_cohort_splicing;
use pulsar_io::fastq::{LongFastqRecord, read_long_fastq};
use pulsar_io::vcf::{format_asj_tsv, format_phased_vcf_with_indels};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub(crate) use crate::real_data::{EvalError, check_exists, load_bench_contigs, load_mapped_gtf};

/// Per-cohort native VCF-free RNA phasing, `ADAR` `A-to-I`, and `ASJ`/`ASE` summary (`H8`).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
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
    pub mean_linkage_r2: f64,
    pub mec_conflicts: usize,
    pub mec_conflict_rate: f64,
    pub asj_junctions: usize,
    pub cis_asj_count: usize,
    pub uncalibrated_cis_asj_count: usize,
    pub ase_driven_count: usize,
    pub snapped_junctions: usize,
    pub rescued_softclips: usize,
    pub recovered_microexons: usize,
    pub circ_rnas: usize,
    pub total_ms: f64,
}

/// Complete `H8` Native VCF-Free RNA Phasing, `A-to-I` Editing & `ASJ`/`ASE` report.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct H8NativePhasingReport {
    pub contig_name: String,
    pub contig_bases: usize,
    pub cohorts: Vec<H8CohortPhasingMetrics>,
    pub total_germline_het_snps: usize,
    pub total_phased_indels: usize,
    pub total_rna_edit_atoi: usize,
    pub total_phase_sets: usize,
    pub total_phased_reads: usize,
    pub mean_linkage_r2: f64,
    pub mec_conflict_rate: f64,
    pub uncalibrated_cis_asj_count: usize,
    pub external_oracle_verified: bool,
    pub whatshap_switch_error_rate: Option<f64>,
    pub whatshap_hamming_rate: Option<f64>,
    pub happy_snp_f1_pct: Option<f64>,
    pub total_asj_junctions: usize,
    pub total_snapped_junctions: usize,
    pub total_rescued_softclips: usize,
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

/// Evaluate the `H8` pass gate using linkage `R^2`, `MEC` conflict rate, `ASJ` FDR calibration,
/// and optional external `whatshap compare` / `hap.py` oracle metrics (`#11`, `#32`).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
pub fn evaluate_h8_gate(
    cohorts: &[H8CohortPhasingMetrics],
    whatshap_ser: Option<f64>,
    whatshap_hamming: Option<f64>,
    happy_snp_f1_pct: Option<f64>,
) -> bool {
    let total_reads: usize = cohorts.iter().map(|c| c.total_reads).sum();
    let mapped_reads: usize = cohorts.iter().map(|c| c.mapped_reads).sum();
    let het_snps: usize = cohorts.iter().map(|c| c.germline_het_snps).sum();
    let phase_sets: usize = cohorts.iter().map(|c| c.phase_sets).sum();
    let phased_reads: usize = cohorts.iter().map(|c| c.phased_reads).sum();
    let uncalibrated_asj: usize = cohorts.iter().map(|c| c.uncalibrated_cis_asj_count).sum();
    if total_reads == 0 || het_snps < 5 || phase_sets < 1 || phased_reads < 10 {
        return false;
    }
    let map_rate = mapped_reads as f64 / total_reads as f64;
    let active: Vec<&H8CohortPhasingMetrics> =
        cohorts.iter().filter(|c| c.phase_sets > 0).collect();
    let mean_r2 = if active.is_empty() {
        0.0
    } else {
        active.iter().map(|c| c.mean_linkage_r2).sum::<f64>() / (active.len() as f64)
    };
    let tot_mec: usize = cohorts.iter().map(|c| c.mec_conflicts).sum();
    let mec_rate = tot_mec as f64 / (phased_reads + tot_mec).max(1) as f64;
    let oracle_ok = whatshap_ser.is_none_or(|ser| ser <= 0.05)
        && whatshap_hamming.is_none_or(|hr| hr <= 0.05)
        && happy_snp_f1_pct.is_none_or(|f1| f1 >= 85.0);

    map_rate >= 0.85 && mean_r2 >= 0.60 && mec_rate <= 0.15 && uncalibrated_asj == 0 && oracle_ok
}

/// Run the `H8` Native VCF-Free RNA Phasing, `ADAR` `A-to-I` Editing & `ASJ`/`ASE` validation.
///
/// # Errors
/// Returns [`EvalError`] if the `chr22` FASTA or `nanoseq` files are missing or unreadable.
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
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
    let (contig_name, contig_bases) = (first.name.clone(), first.seq.len());
    let txs = load_mapped_gtf(&gtf_path, &cname_map)?;
    let index = VariantSplicedIndex::try_build(&contigs, &[], &txs)?;

    let mut cohorts = Vec::with_capacity(H8_SPECS.len());
    for (cid, proto, files, min_dp) in H8_SPECS {
        cohorts.push(eval_h8_cohort(
            repo_root,
            &index,
            (cid, proto),
            files,
            (max_reads_per_file, min_dp),
        )?);
    }
    let total_germline_het_snps = cohorts.iter().map(|c| c.germline_het_snps).sum();
    let total_phased_indels = cohorts.iter().map(|c| c.phased_indels).sum();
    let total_rna_edit_atoi = cohorts.iter().map(|c| c.rna_edit_atoi_sites).sum();
    let total_phase_sets = cohorts.iter().map(|c| c.phase_sets).sum();
    let total_phased_reads: usize = cohorts.iter().map(|c| c.phased_reads).sum();
    let total_asj_junctions = cohorts.iter().map(|c| c.asj_junctions).sum();
    let total_snapped_junctions = cohorts.iter().map(|c| c.snapped_junctions).sum();
    let total_rescued_softclips = cohorts.iter().map(|c| c.rescued_softclips).sum();
    let uncalibrated_cis_asj_count = cohorts.iter().map(|c| c.uncalibrated_cis_asj_count).sum();
    let active: Vec<&H8CohortPhasingMetrics> =
        cohorts.iter().filter(|c| c.phase_sets > 0).collect();
    let mean_linkage_r2 = active.iter().map(|c| c.mean_linkage_r2).sum::<f64>()
        / (active.len().max(1) as f64)
        * f64::from(u8::from(!active.is_empty()));
    let tot_mec: usize = cohorts.iter().map(|c| c.mec_conflicts).sum();
    let mec_conflict_rate = tot_mec as f64 / (total_phased_reads + tot_mec).max(1usize) as f64;
    let pass = evaluate_h8_gate(&cohorts, None, None, None);

    Ok(H8NativePhasingReport {
        contig_name,
        contig_bases,
        cohorts,
        total_germline_het_snps,
        total_phased_indels,
        total_rna_edit_atoi,
        total_phase_sets,
        total_phased_reads,
        mean_linkage_r2,
        mec_conflict_rate,
        uncalibrated_cis_asj_count,
        external_oracle_verified: false,
        whatshap_switch_error_rate: None,
        whatshap_hamming_rate: None,
        happy_snp_f1_pct: None,
        total_asj_junctions,
        total_snapped_junctions,
        total_rescued_softclips,
        pass,
    })
}

#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn summarize_phasing_quality(ph: &NativePhasingReport) -> (u32, usize, f64, usize, f64, usize) {
    let max_span_bp = ph
        .phase_sets
        .iter()
        .map(|ps| ps.genomic_span_bp)
        .max()
        .unwrap_or(0);
    let max_snps = ph
        .phase_sets
        .iter()
        .map(|ps| ps.num_snps)
        .max()
        .unwrap_or(0);
    let phased_vars: Vec<_> = ph
        .variants
        .iter()
        .filter(|v| v.phase_set_1b.is_some())
        .collect();
    let mean_linkage_r2 = if phased_vars.is_empty() {
        0.0
    } else {
        phased_vars.iter().map(|v| v.linkage_r2).sum::<f64>() / (phased_vars.len() as f64)
    };
    let mec_conflicts: usize = ph
        .phase_sets
        .iter()
        .map(|ps| ps.mec_conflicts as usize)
        .sum();
    let mec_conflict_rate = mec_conflicts as f64 / (ph.phased_reads + mec_conflicts).max(1) as f64;
    let uncalibrated = ph
        .asj_rows
        .iter()
        .filter(|r| {
            r.classification == AsjClass::CisAlleleSpecific
                && (r.delta_psi.abs() < 0.20 || r.padj_fdr > 0.05 || !r.padj_fdr.is_finite())
        })
        .count();
    (
        max_span_bp,
        max_snps,
        mean_linkage_r2,
        mec_conflicts,
        mec_conflict_rate,
        uncalibrated,
    )
}

/// Align and phase ONT direct RNA reads as `pulsar align --preset ont-drna` does, with qualities.
pub(crate) fn align_ont_drna(
    index: &VariantSplicedIndex,
    reads: Vec<LongFastqRecord>,
) -> (AlignBatchSummary, NativePhasingReport) {
    let cfg = PulsarConfig::from_preset(PulsarPreset::OntDrna);
    let pcfg = cfg.phasing.to_phasing_config_for_preset(&cfg.preset);
    let (seqs, quals): (Vec<_>, Vec<_>) = reads.into_iter().map(|r| (r.seq, r.qual)).unzip();
    let mut offsets = vec![0u64];
    offsets.extend(seqs.iter().scan(0u64, |end, s| {
        *end += s.len() as u64;
        Some(*end)
    }));
    let mut bins = FlatQualBins::new(&offsets);
    for (i, q) in quals.iter().enumerate() {
        bins.set_read_qual(i, q);
    }
    let align = |s: &Vec<u8>| align_long_read(index, s, &cfg.align);
    let mut alns: Vec<_> = seqs.par_iter().map(align).collect();
    let refine_report = refine_long_cohort_splicing(index, &seqs, &mut alns, &cfg.align);
    let reads = seqs.as_slice();
    let mut ph =
        phase_long_alignments_store_with_quals(index, reads, &mut alns, Some(&bins), &pcfg);
    (ph.refine_report, ph.exonic_spans) = (refine_report, exonic_spans(&alns));
    let summary = summarize_long_alignments(index, &alns, &cfg.align, PulsarPreset::OntDrna);
    (summary, ph)
}

fn eval_h8_cohort(
    repo_root: &Path,
    index: &VariantSplicedIndex,
    meta: (&str, &str),
    files: &[&str],
    (max_reads, min_depth): (Option<usize>, u32),
) -> Result<H8CohortPhasingMetrics, EvalError> {
    let (cohort_id, protocol) = meta;
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    for f in files {
        let p = repo_root.join("data/raw/nanoseq").join(f);
        check_exists(&p)?; // a cohort without one of its files is another cohort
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
    let (
        max_phase_set_span_bp,
        max_phase_set_snps,
        mean_linkage_r2,
        mec_conflicts,
        mec_conflict_rate,
        uncalibrated_cis_asj_count,
    ) = summarize_phasing_quality(&ph);

    Ok(H8CohortPhasingMetrics {
        cohort_id: cohort_id.to_owned(),
        protocol: protocol.to_owned(),
        total_reads: seqs.len(),
        mapped_reads: summary.mapped_fragments,
        germline_het_snps: ph.germline_het_count,
        phased_indels: ph
            .indels
            .iter()
            .filter(|d| d.delta_len != 0 && d.phase_set_1b.is_some())
            .count(),
        rna_edit_atoi_sites: ph.rna_edit_atoi_count,
        rna_edit_ctou_sites: ph.rna_edit_ctou_count,
        phase_sets: ph.phase_sets.len(),
        max_phase_set_span_bp,
        max_phase_set_snps,
        phased_reads: ph.phased_reads,
        mean_linkage_r2,
        mec_conflicts,
        mec_conflict_rate,
        asj_junctions: ph.asj_rows.len(),
        cis_asj_count: ph.cis_asj_count,
        uncalibrated_cis_asj_count,
        ase_driven_count: ph.ase_driven_count,
        snapped_junctions: ph.refine_report.snapped_junctions,
        rescued_softclips: ph.refine_report.rescued_softclip_overhangs,
        recovered_microexons: ph.refine_report.recovered_microexons,
        circ_rnas: ph.refine_report.circ_rnas.len(),
        total_ms,
    })
}

pub fn write_optional_phasing_outputs(
    contigs: &[(String, usize)],
    sample_name: &str,
    ph_rep: &NativePhasingReport,
    out_phased_vcf: Option<&Path>,
    out_asj: Option<&Path>,
) -> Result<(), EvalError> {
    if let Some(vp) = out_phased_vcf {
        let body =
            format_phased_vcf_with_indels(&ph_rep.variants, &ph_rep.indels, contigs, sample_name);
        pulsar_io::partial_file::write_output(vp, body).map_err(|source| {
            pulsar_io::error::IoError::File {
                path: vp.to_path_buf(),
                source,
            }
        })?;
    }
    if let Some(ap) = out_asj {
        let names: Vec<String> = contigs.iter().map(|(n, _)| n.clone()).collect();
        let body = format_asj_tsv(&names, &ph_rep.asj_rows);
        pulsar_io::partial_file::write_output(ap, body).map_err(|source| {
            pulsar_io::error::IoError::File {
                path: ap.to_path_buf(),
                source,
            }
        })?;
    }
    Ok(())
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
            "- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `{}` germline het SNPs, `{}` phased indels/MNPs, `{}` `ADAR` `A-to-I` sites, `{}` multi-SNP Phase Sets (`PS`), `{}` phased reads (mean linkage `R^2 = {:.3}`, `MEC` conflict rate `{:.2}%`), `{}` snapped junctions, `{}` `1.1-pass` rescued soft-clips, `{}` phased `ASJ` splice junctions — **{}**\n",
            self.total_germline_het_snps,
            self.total_phased_indels,
            self.total_rna_edit_atoi,
            self.total_phase_sets,
            self.total_phased_reads,
            self.mean_linkage_r2,
            self.mec_conflict_rate * 100.0,
            self.total_snapped_junctions,
            self.total_rescued_softclips,
            self.total_asj_junctions,
            verd
        );
        let _ = writeln!(
            s,
            "| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads (`R^2` / `MEC`) | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |"
        );
        let _ = writeln!(s, "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
        for c in &self.cohorts {
            let _ = writeln!(
                s,
                "| `{}` | {} | {} ({}) | {} ({}) | {} / {} | {} | {} bp ({}) | {} ({:.2} / {:.1}%) | {} / {} | {} ({} / {}) | {:.2} |",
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
                c.mean_linkage_r2,
                c.mec_conflict_rate * 100.0,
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

/// Honest locus agreement metrics between pulsar and an external aligner oracle (`#7`).
#[derive(Debug, Copy, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LocusAgreementMetrics {
    pub both_mapped: usize,
    pub pulsar_only_mapped: usize,
    pub oracle_only_mapped: usize,
    pub concordant_loci: usize,
    pub discordant_loci: usize,
    pub exact_boundary_matches: usize,
    pub agree_among_both_mapped_pct: f64,
    pub agree_among_union_mapped_pct: f64,
    pub exact_boundary_agreement_pct: f64,
    pub locus_agreement_tol100bp_pct: f64,
    pub locus_agreement_tol250bp_pct: f64,
}

/// Compare pulsar fragment loci against an oracle map keyed by query ID with chromosome checking (`#7`).
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn compute_locus_agreement<'a, I>(
    queries: I,
    oracle_loci: &FxHashMap<String, (u8, u32, u32)>,
    primary_tol_bp: u32,
) -> LocusAgreementMetrics
where
    I: IntoIterator<Item = (&'a str, Option<FragmentLocus>)>,
{
    let (mut both, mut pulsar_only, mut oracle_only) = (0usize, 0usize, 0usize);
    let (mut concordant, mut discordant, mut exact) = (0usize, 0usize, 0usize);
    let (mut tol100_ok, mut tol250_ok) = (0usize, 0usize);

    for (qname, loc_opt) in queries {
        match (loc_opt, oracle_loci.get(qname).copied()) {
            (Some(loc), Some((o_chrom, o_start, o_end))) => {
                both += 1;
                let same_chrom = loc.chrom_id == o_chrom;
                let is_multi_or_long = loc.is_spliced || o_end.saturating_sub(o_start) >= 500;
                let within = |tol: u32| {
                    same_chrom
                        && ((loc.start.abs_diff(o_start) <= tol && loc.end.abs_diff(o_end) <= tol)
                            || (is_multi_or_long
                                && loc.start < o_end
                                && o_start < loc.end
                                && (tol >= 250
                                    || loc.start.abs_diff(o_start) <= tol
                                    || loc.end.abs_diff(o_end) <= tol)))
                };
                tol100_ok += usize::from(within(100));
                tol250_ok += usize::from(within(250));
                exact += usize::from(same_chrom && loc.start == o_start && loc.end == o_end);
                if within(primary_tol_bp) {
                    concordant += 1;
                } else {
                    discordant += 1;
                }
            }
            (Some(_), None) => pulsar_only += 1,
            (None, Some(_)) => oracle_only += 1,
            (None, None) => {}
        }
    }
    let union_mapped = both + pulsar_only + oracle_only;
    LocusAgreementMetrics {
        both_mapped: both,
        pulsar_only_mapped: pulsar_only,
        oracle_only_mapped: oracle_only,
        concordant_loci: concordant,
        discordant_loci: discordant,
        exact_boundary_matches: exact,
        agree_among_both_mapped_pct: 100.0 * crate::ratio_f64(concordant, both),
        agree_among_union_mapped_pct: 100.0 * crate::ratio_f64(concordant, union_mapped),
        exact_boundary_agreement_pct: 100.0 * crate::ratio_f64(exact, both),
        locus_agreement_tol100bp_pct: 100.0 * crate::ratio_f64(tol100_ok, both),
        locus_agreement_tol250bp_pct: 100.0 * crate::ratio_f64(tol250_ok, both),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::aligner::IndexContig;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// Five reads carry a homozygous `A>C`: too few for the cDNA rules, enough for the direct RNA
    /// rules if the base qualities are good (`results/H9A_dRNA_preset.md`).
    #[test]
    fn h9a_reads_are_called_with_the_ont_drna_preset_and_their_qualities() {
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let mut genome: Vec<u8> = (0..8_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        genome[3_395..3_406].copy_from_slice(b"GTCATACTGCA");
        let contig = IndexContig {
            name: "chr1".to_owned(),
            seq: genome.clone(),
        };
        let index = VariantSplicedIndex::try_build(&[contig], &[], &[]).expect("index");
        genome[3_400] = b'C';
        let calls = |qual: u8| {
            let read = |i: usize| LongFastqRecord {
                id: format!("r{i}"),
                seq: genome[3_000..3_800].to_vec(),
                qual: vec![qual; 800],
            };
            let (_, ph) = align_ont_drna(&index, (0..5).map(read).collect());
            ph.variants.iter().map(|v| v.pos_0b).collect::<Vec<_>>()
        };
        assert_eq!((calls(b'I'), calls(b'&')), (vec![3_400], Vec::new()));
    }

    #[test]
    fn h8_gate_rejects_low_linkage_high_mec_uncalibrated_asj_or_failed_whatshap() {
        let good = H8CohortPhasingMetrics {
            cohort_id: "c1".to_owned(),
            protocol: "ONT".to_owned(),
            total_reads: 100,
            mapped_reads: 95,
            germline_het_snps: 10,
            phase_sets: 2,
            phased_reads: 40,
            mean_linkage_r2: 0.92,
            mec_conflicts: 1,
            mec_conflict_rate: 1.0 / 41.0,
            uncalibrated_cis_asj_count: 0,
            ..H8CohortPhasingMetrics::default()
        };
        assert!(evaluate_h8_gate(
            std::slice::from_ref(&good),
            None,
            None,
            None
        ));
        assert!(evaluate_h8_gate(
            std::slice::from_ref(&good),
            Some(0.02),
            Some(0.03),
            Some(91.0)
        ));
        assert!(!evaluate_h8_gate(
            std::slice::from_ref(&good),
            Some(0.08),
            Some(0.03),
            Some(91.0)
        ));
        assert!(!evaluate_h8_gate(
            std::slice::from_ref(&good),
            Some(0.02),
            Some(0.03),
            Some(79.0)
        ));

        let mut low_r2 = good.clone();
        low_r2.mean_linkage_r2 = 0.35;
        assert!(!evaluate_h8_gate(&[low_r2], None, None, None));

        let mut bad_asj = good;
        bad_asj.uncalibrated_cis_asj_count = 1;
        assert!(!evaluate_h8_gate(&[bad_asj], None, None, None));
    }
}
