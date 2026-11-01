//! Integration tests for PULSAR `H5` real human RNA-seq + `VCF` + `FRASER` 2.0 validation.

use std::path::PathBuf;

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
fn test_h5_real_data_validation() -> Result<(), Box<dyn std::error::Error>> {
    let repo_root = find_workspace_root()?;
    let rnavar_dir = repo_root.join("data/raw/rnavar");
    if !rnavar_dir.exists() {
        // Dataset not present in CI environment; skip gracefully.
        return Ok(());
    }

    let report = run_h5_real_data_validation(&repo_root, Some(1_000), false)?;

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

    let summary = report.markdown_summary();
    assert!(!summary.is_empty(), "markdown summary should not be empty");
    Ok(())
}

#[test]
fn test_h5_with_grch38_chr22() -> Result<(), Box<dyn std::error::Error>> {
    let repo_root = find_workspace_root()?;
    let chr22_p =
        repo_root.join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz");
    if !chr22_p.exists() {
        return Ok(());
    }

    let report = run_h5_real_data_validation(&repo_root, Some(500), true)?;
    let Some(c22) = &report.grch38_chr22 else {
        return Err("expected grch38_chr22 metrics to be present".into());
    };
    assert!(
        c22.total_bases > 50_000_000,
        "expected > 50 Mbp on chr22, got {}",
        c22.total_bases
    );
    assert!(c22.total_seeds > 0, "expected non-zero seed count on chr22");
    assert!(c22.mbp_per_sec > 0.0, "expected positive indexing rate");
    Ok(())
}
