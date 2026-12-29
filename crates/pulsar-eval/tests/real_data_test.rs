//! Integration tests for PULSAR `H5` real human RNA-seq + `VCF` + `FRASER` 2.0 validation.

#[path = "../../pulsar-io/tests/support/mod.rs"]
mod support;

use std::path::PathBuf;

use pulsar_eval::long_read::{
    run_custom_long_benchmark, run_h7_long_read_validation, run_h8_native_phasing_validation,
};
use pulsar_eval::real_data::run_h5_real_data_validation;

fn find_workspace_root() -> Result<PathBuf, String> {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let root = manifest_dir
        .parent()
        .and_then(|p| p.parent())
        .ok_or_else(|| "cannot locate workspace root".to_owned())?;
    Ok(root.to_path_buf())
}

#[test]
fn test_h5_real_data_validation_and_chr22() -> Result<(), Box<dyn std::error::Error>> {
    let repo_root = find_workspace_root()?;
    if !support::data_or_skip(
        "test_h5_real_data_validation_and_chr22",
        &repo_root,
        &["data/raw/rnavar"],
    ) {
        return Ok(());
    }
    let has_chr22 = repo_root
        .join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz")
        .exists();

    let report = run_h5_real_data_validation(&repo_root, Some(1_000), has_chr22)?;

    assert!(
        report.rnavar.mapped_fragments > 700,
        "expected > 700 mapped fragments in rnavar, got {}",
        report.rnavar.mapped_fragments
    );
    assert!(
        report.rnavar.star_concordance_rate > 0.80,
        "expected > 0.80 STAR concordance rate in rnavar, got {:.4}",
        report.rnavar.star_concordance_rate
    );
    assert_eq!(
        report.geuvadis_chrx.samples_aligned, 4,
        "expected 4 Geuvadis samples aligned, got {}",
        report.geuvadis_chrx.samples_aligned
    );
    assert!(
        report.geuvadis_chrx.err188383_concordance_rate > 0.80,
        "expected > 0.80 ERR188383 concordance rate, got {:.4}",
        report.geuvadis_chrx.err188383_concordance_rate
    );

    if has_chr22 {
        let Some(c22) = &report.grch38_chr22 else {
            return Err("expected grch38_chr22 metrics to be present".into());
        };
        assert!(c22.total_bases > 50_000_000);
        assert!(c22.total_seeds > 0);
        assert!(c22.mbp_per_sec > 0.0);
    }

    let summary = report.markdown_summary();
    assert!(!summary.is_empty(), "markdown summary should not be empty");
    Ok(())
}

#[test]
fn test_h7_long_read_rnaseq_validation() -> Result<(), Box<dyn std::error::Error>> {
    let repo_root = find_workspace_root()?;
    if !support::data_or_skip(
        "test_h7_long_read_rnaseq_validation",
        &repo_root,
        &[
            "data/raw/nanoseq/chr22_1-17500000.gtf",
            "data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz",
        ],
    ) {
        return Ok(());
    }
    let report = run_h7_long_read_validation(&repo_root, Some(500))?;
    // The registered junction gate (exact F1 >= 0.70 or +-10 bp F1 >= 0.80) is not met yet (H7 is
    // FAIL in results/SUMMARY.md); `h7_gate` has its own test. Guard what the aligner does reach.
    assert!(report.mapped_reads >= 900);
    assert!(report.overall_concordance_rate >= 0.85);
    assert!(report.overall_relaxed_tol10bp_f1 >= 0.30);
    let verdict = if report.pass { "PASS" } else { "FAIL" };
    assert!(report.markdown_summary().contains(verdict));

    let pacbio_fq = repo_root.join("data/raw/nanoseq/alz.ccs.fastq.gz");
    if pacbio_fq.exists() {
        let pb = run_custom_long_benchmark(
            &repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz"),
            Some(&repo_root.join("data/raw/nanoseq/chr22_1-17500000.gtf")),
            &[pacbio_fq],
            true,
        )?;
        assert_eq!(pb.total_reads, 100);
        assert!(pb.mapped_reads >= 95);
        // Most alz.ccs reads are not from chr22: minimap2 -ax splice:hq on the whole chromosome
        // splices only 29/100, mostly with >100 kb introns. a902fb8 cut spurious splices 87 -> 43,
        // so the old `>= 80` rewarded false splices; this only guards against splicing collapsing.
        assert!(pb.spliced_reads >= 30, "spliced {}", pb.spliced_reads);
    }

    let h8 = run_h8_native_phasing_validation(&repo_root, Some(500))?;
    assert!(h8.pass, "H8 native RNA phasing gate must pass");
    assert!(h8.total_germline_het_snps >= 10);
    assert!(h8.total_phase_sets >= 2);
    assert!(h8.total_phased_reads >= 30);
    assert!(h8.markdown_summary().contains("PASS"));
    Ok(())
}
