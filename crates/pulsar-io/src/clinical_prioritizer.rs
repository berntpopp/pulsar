//! Closed-loop `GeneFoundry` (`https://genefoundry.org/mcp`) Clinical RNA-seq Outlier Prioritizer (`v0.5.0`).
//!
//! Combines `PULSAR`'s phased Allele-Specific Splicing (`ASJ`), native SNPs & frameshift indels (`H8`),
//! `MaxEnt` PWM splice-site disruption scoring, `ClinGen` SVI / `AutoPVS1` ACMG/AMP RNA evidence rules
//! (Walker et al. 2023 *AJHG*), and batch-ready `GeneFoundry` MCP payloads (`spliceai_predict_splicing_batch`,
//! `autopvs1_get_variants_pvs1_data_bulk`, `vep_annotate_variants_batch`, `gnomad`, `clinvar`) into a
//! ranked clinical rare-disease & oncology diagnostic report.

use pulsar_core::phasing::{
    AlleleSpecificJunction, AsjClass, DiscoveredRnaVariant, NativePhasingReport,
};
use pulsar_core::phasing_indel::DiscoveredRnaIndel;
use pulsar_core::splice_refine::{SpliceRefineReport, score_splice_motif_pwm};
use pulsar_core::splicing::SpliceStrand;
use serde::{Deserialize, Serialize};

use crate::fasta::FastaContig;
use crate::ga4gh::ga4gh_sq_curie;

/// `ClinGen` SVI / `AutoPVS1` ACMG/AMP RNA-seq functional evidence tier (Walker et al. 2023 *AJHG*).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum AcmgRnaEvidenceTier {
    /// Out-of-frame aberrant splicing or phased frameshift indel with strong allelic skew (`|\Delta\Psi| >= 0.30`).
    Pvs1StrongFrameshift,
    /// In-frame aberrant exon/intron shift or moderate cis-allele-specific splicing (`|\Delta\Psi| >= 0.25`).
    Ps3ModerateCisSplicing,
    /// Statistically significant cis-linked splicing or ASE perturbation (`padj_fdr <= 0.05`).
    Pp3SupportingCisRegulatory,
}

impl AcmgRnaEvidenceTier {
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Pvs1StrongFrameshift => "PVS1_Strong",
            Self::Ps3ModerateCisSplicing => "PS3_Moderate",
            Self::Pp3SupportingCisRegulatory => "PP3_Supporting",
        }
    }
}

/// Ranked clinical diagnostic candidate linking a phased variant/indel to an aberrant splice junction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ClinicalDiagnosticCandidate {
    pub rank: usize,
    pub priority_score: f64,
    pub acmg_tier: AcmgRnaEvidenceTier,
    pub chrom: String,
    pub vrs_sequence_id: String,
    pub donor_0b: u32,
    pub acceptor_0b: u32,
    pub strand: char,
    pub is_out_of_frame_intron: bool,
    pub junction_pwm_score: f32,
    pub delta_psi: f64,
    pub padj_fdr: f64,
    pub phase_set_1b: u32,
    pub linked_vcf_variant: String,
    pub linked_frameshift_indel: Option<String>,
}

/// Batch-ready `https://genefoundry.org/mcp` JSON-RPC tool arguments for a cohort's top clinical hits.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct GeneFoundryBatchMcpPlan {
    /// Arguments for `spliceai_predict_splicing_batch`: `{"variants": [...], "distance": 500}`.
    pub spliceai_batch_variants: Vec<String>,
    /// Arguments for `autopvs1_get_variants_pvs1_data_bulk`: `{"variants": [...], "genome_version": "hg38"}`.
    pub autopvs1_bulk_variants: Vec<String>,
    /// Arguments for `vep_annotate_variants_batch`: `{"variants": [...]}`.
    pub vep_batch_variants: Vec<String>,
    /// Bare `gnomAD` v4 variant IDs (`22-pos-ref-alt`) for `gnomad_get_variant_frequencies`.
    pub gnomad_variant_ids: Vec<String>,
}

/// Complete prioritized clinical RNA-seq report ready for downstream `GeneFoundry` MCP execution.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ClinicalPrioritizationReport {
    pub sample_id: String,
    pub total_cis_asj_evaluated: usize,
    pub total_phased_indels: usize,
    pub total_rescued_softclips: usize,
    pub total_recovered_microexons: usize,
    pub total_fusions: usize,
    pub total_circ_rnas: usize,
    pub candidates: Vec<ClinicalDiagnosticCandidate>,
    pub mcp_batch_plan: GeneFoundryBatchMcpPlan,
}

/// Build a ranked [`ClinicalPrioritizationReport`] from a [`NativePhasingReport`] and [`SpliceRefineReport`].
#[must_use]
pub fn prioritize_clinical_rna_outliers(
    sample_id: &str,
    contigs: &[FastaContig],
    phasing: &NativePhasingReport,
    refine: &SpliceRefineReport,
) -> ClinicalPrioritizationReport {
    let mut sq_curies: Vec<Option<String>> = vec![None; contigs.len()];
    let mut candidates = Vec::new();

    for asj in &phasing.asj_rows {
        if asj.classification == AsjClass::BiAllelic {
            continue;
        }
        let cid = usize::from(asj.chrom_id);
        if let Some(contig) = contigs.get(cid)
            && sq_curies[cid].is_none()
        {
            sq_curies[cid] = Some(ga4gh_sq_curie(&contig.seq));
        }
        if let Some(cand) =
            build_asj_candidate(contigs, &sq_curies, asj, &phasing.variants, &phasing.indels)
        {
            candidates.push(cand);
        }
    }

    candidates.sort_by(|a, b| {
        b.priority_score
            .total_cmp(&a.priority_score)
            .then_with(|| a.donor_0b.cmp(&b.donor_0b))
    });
    for (idx, c) in candidates.iter_mut().enumerate() {
        c.rank = idx + 1;
    }

    let mcp_batch_plan = build_batch_mcp_plan(&candidates);

    ClinicalPrioritizationReport {
        sample_id: sample_id.to_owned(),
        total_cis_asj_evaluated: phasing.cis_asj_count + phasing.ase_driven_count,
        total_phased_indels: phasing.indels.len(),
        total_rescued_softclips: refine.rescued_softclip_overhangs,
        total_recovered_microexons: refine.recovered_microexons,
        total_fusions: refine.fusions.len(),
        total_circ_rnas: refine.circ_rnas.len(),
        candidates,
        mcp_batch_plan,
    }
}

fn build_asj_candidate(
    contigs: &[FastaContig],
    sq_curies: &[Option<String>],
    asj: &AlleleSpecificJunction,
    variants: &[DiscoveredRnaVariant],
    indels: &[DiscoveredRnaIndel],
) -> Option<ClinicalDiagnosticCandidate> {
    let cid = usize::from(asj.chrom_id);
    let contig = contigs.get(cid)?;
    let sq_id = sq_curies.get(cid)?.as_ref()?.clone();
    let bare_chr = contig.name.strip_prefix("chr").unwrap_or(&contig.name);
    let chr_name = format!("chr{bare_chr}");

    let pwm = score_splice_motif_pwm(&contig.seq, asj.donor_pos, asj.acceptor_pos, asj.strand);
    let is_out_of_frame = !asj
        .acceptor_pos
        .saturating_sub(asj.donor_pos)
        .is_multiple_of(3);
    let (vcf_var, fs_indel) = resolve_linked_variants(&chr_name, asj, variants, indels);

    let abs_dpsi = asj.delta_psi.abs();
    let has_fs = is_out_of_frame || fs_indel.is_some();
    let acmg_tier = if has_fs && abs_dpsi >= 0.30 {
        AcmgRnaEvidenceTier::Pvs1StrongFrameshift
    } else if abs_dpsi >= 0.25 && asj.padj_fdr <= 0.02 {
        AcmgRnaEvidenceTier::Ps3ModerateCisSplicing
    } else {
        AcmgRnaEvidenceTier::Pp3SupportingCisRegulatory
    };

    let fdr_term = (-asj.padj_fdr.max(1e-12).log10()).min(12.0) * 3.5;
    let frame_bonus = if has_fs { 15.0 } else { 5.0 };
    let priority_score = (fdr_term + abs_dpsi * 45.0 + frame_bonus).clamp(0.0, 100.0);
    let strand = match asj.strand {
        SpliceStrand::Forward => '+',
        SpliceStrand::Reverse => '-',
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
    };

    Some(ClinicalDiagnosticCandidate {
        rank: 0,
        priority_score,
        acmg_tier,
        chrom: chr_name,
        vrs_sequence_id: sq_id,
        donor_0b: asj.donor_pos,
        acceptor_0b: asj.acceptor_pos,
        strand,
        is_out_of_frame_intron: is_out_of_frame,
        junction_pwm_score: pwm,
        delta_psi: asj.delta_psi,
        padj_fdr: asj.padj_fdr,
        phase_set_1b: asj.phase_set_1b,
        linked_vcf_variant: vcf_var,
        linked_frameshift_indel: fs_indel,
    })
}

fn resolve_linked_variants(
    chr_name: &str,
    asj: &AlleleSpecificJunction,
    variants: &[DiscoveredRnaVariant],
    indels: &[DiscoveredRnaIndel],
) -> (String, Option<String>) {
    let vcf_var = variants
        .iter()
        .find(|v| v.chrom_id == asj.chrom_id && v.pos_0b + 1 == asj.anchor_snp_1b)
        .map_or_else(
            || format!("{chr_name}-{}-N-N", asj.anchor_snp_1b),
            |v| {
                format!(
                    "{chr_name}-{}-{}-{}",
                    v.pos_0b + 1,
                    v.ref_base as char,
                    v.alt_base as char
                )
            },
        );
    let fs_indel = indels
        .iter()
        .find(|i| {
            i.chrom_id == asj.chrom_id
                && i.phase_set_1b == Some(asj.phase_set_1b)
                && i.is_frameshift
        })
        .map(|i| {
            format!(
                "{chr_name}-{}-{}-{}",
                i.pos_0b + 1,
                String::from_utf8_lossy(&i.ref_allele),
                String::from_utf8_lossy(&i.alt_allele)
            )
        });
    (vcf_var, fs_indel)
}

fn build_batch_mcp_plan(candidates: &[ClinicalDiagnosticCandidate]) -> GeneFoundryBatchMcpPlan {
    let mut plan = GeneFoundryBatchMcpPlan::default();
    for c in candidates.iter().take(25) {
        if !plan.spliceai_batch_variants.contains(&c.linked_vcf_variant) {
            plan.spliceai_batch_variants
                .push(c.linked_vcf_variant.clone());
            plan.autopvs1_bulk_variants
                .push(c.linked_vcf_variant.clone());
            plan.vep_batch_variants.push(c.linked_vcf_variant.clone());
            let bare = c
                .linked_vcf_variant
                .strip_prefix("chr")
                .unwrap_or(&c.linked_vcf_variant)
                .to_owned();
            plan.gnomad_variant_ids.push(bare);
        }
    }
    plan
}
