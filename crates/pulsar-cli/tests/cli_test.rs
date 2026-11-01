//! Integration test for the `pulsar` CLI binary (`smoke --quick --no-write` and `ga4gh-header`).

use std::path::PathBuf;
use std::process::Command;

fn repo_root() -> PathBuf {
    let mut dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    dir.pop();
    dir.pop();
    dir
}

#[test]
fn cli_smoke_h1_quick_and_ga4gh_header_succeed() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let root = repo_root();

    let smoke_out = Command::new(bin)
        .args([
            "smoke",
            "h1",
            "--quick",
            "--no-write",
            "--repo-root",
            &root.display().to_string(),
        ])
        .output();
    assert!(smoke_out.is_ok(), "failed to execute pulsar binary");
    if let Ok(out) = smoke_out {
        assert!(out.status.success(), "pulsar smoke h1 --quick failed");
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(text.contains("H1 — Two-Stage CCD Write-Combining Radix Binning"));
    }

    let fasta = root.join("data/raw/rnavar/genome.fasta");
    if fasta.exists() {
        let ga4gh_out = Command::new(bin)
            .args(["ga4gh-header", &fasta.display().to_string()])
            .output();
        assert!(ga4gh_out.is_ok(), "failed to execute pulsar ga4gh-header");
        if let Ok(out) = ga4gh_out {
            assert!(out.status.success(), "pulsar ga4gh-header failed");
            let text = String::from_utf8_lossy(&out.stdout);
            assert!(text.contains("AN:ga4gh:SQ.FK9w6vw-j7KMZcDEcbXEv_pavfZNE0Ke"));
        }
    }
}
