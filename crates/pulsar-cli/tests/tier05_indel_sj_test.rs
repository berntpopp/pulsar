//! Tier-0.5 deterministic splice-boundary indel regression test (`P3.1` / `#421`).
//!
//! Runs `pulsar align --preset sr` on `fixtures/tier05_indel_sj/` (49 KB synthetic fixture).
//! On `v0.26.0` (`0370efd`), `G3` (donor-edge 4-bp DEL, `is_near_sj` bug) and `G4`
//! (acceptor-adjacent 2-bp INS, H-B1 bug) leak through as `PASS`. With `P3.1`, both are blocked
//! while donor/acceptor non-`3n` clean-flank deletions (`G1`, `G2`) and interior insertions (`G6`)
//! remain `PASS`, and `G5` (`3n` NAGNAG) stays blocked.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/tier05_indel_sj")
}

fn run_align(bin: &str, fix: &Path, out_dir: &Path, threads: &str) -> String {
    let bam = out_dir.join(format!("out_{threads}t.bam"));
    let vcf = out_dir.join(format!("out_{threads}t.vcf"));
    let out = Command::new(bin)
        .args(["align", "--preset", "sr", "--threads", threads])
        .args(["--fasta", &fix.join("ref.fa").display().to_string()])
        .args(["--gtf", &fix.join("genes.gtf").display().to_string()])
        .args([
            "--pair",
            &fix.join("r1.fq").display().to_string(),
            &fix.join("r2.fq").display().to_string(),
        ])
        .args(["-o", &bam.display().to_string()])
        .args(["--out-vcf", &vcf.display().to_string()])
        .output();
    assert!(
        out.as_ref().is_ok_and(|o| o.status.success()),
        "pulsar align failed at {threads}T: {out:?}"
    );
    fs::read_to_string(&vcf).unwrap_or_default()
}

fn pass_indel_sites(vcf: &str) -> Vec<(u32, String, String)> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            if c.len() >= 7 && c[6] == "PASS" && (c[3].len() != 1 || c[4].len() != 1) {
                Some((c[1].parse::<u32>().ok()?, c[3].to_owned(), c[4].to_owned()))
            } else {
                None
            }
        })
        .collect()
}

#[test]
fn tier05_splice_boundary_indels_block_v026_fps_and_preserve_tps() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let fix = fixture_dir();
    let tmp = std::env::temp_dir().join(format!("pulsar_tier05_sj_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);

    let vcf_1t = run_align(bin, &fix, &tmp, "1");
    let vcf_4t = run_align(bin, &fix, &tmp, "4");
    assert_eq!(vcf_1t, vcf_4t, "Tier-0.5 VCF must be identical at 1T == 4T");

    let calls = pass_indel_sites(&vcf_1t);
    let expected = vec![
        (496u32, "AGC".to_owned(), "A".to_owned()),
        (2102u32, "ACG".to_owned(), "A".to_owned()),
        (6924u32, "G".to_owned(), "GACGT".to_owned()),
    ];
    assert_eq!(
        calls, expected,
        "Expected exact PASS indels (G1, G2, G6) and 0 leaks on G3/G4/G5; got:\n{vcf_1t}"
    );
    let _ = fs::remove_dir_all(&tmp);
}
