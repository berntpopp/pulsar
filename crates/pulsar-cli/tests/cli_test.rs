//! Integration tests for the `pulsar` CLI binary (`--version`, `smoke`, `ga4gh-header`, and `bench`).

use std::fs;
use std::path::{Path, PathBuf};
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

    let ver_out = Command::new(bin).arg("--version").output();
    assert!(ver_out.is_ok());
    if let Ok(out) = ver_out {
        assert!(out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stdout)
                .contains(concat!("pulsar ", env!("CARGO_PKG_VERSION")))
        );
    }

    let help_out = Command::new(bin).arg("--help").output();
    assert!(help_out.is_ok_and(|o| o.status.success()));

    for target in ["h1", "h2", "h3", "h4"] {
        let smoke_out = Command::new(bin)
            .args([
                "smoke",
                target,
                "--quick",
                "--no-write",
                "--repo-root",
                &root.display().to_string(),
            ])
            .output();
        assert!(
            smoke_out.is_ok_and(|o| o.status.success()),
            "pulsar smoke {target} --quick failed"
        );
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

    verify_smoke_h7_h8(bin, &root);
}

fn verify_smoke_h7_h8(bin: &str, root: &Path) {
    if !root.join("data/raw/nanoseq/chr22_1-17500000.gtf").exists()
        || !root
            .join("data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz")
            .exists()
    {
        return;
    }
    for target in ["h7", "h8"] {
        let h_out = Command::new(bin)
            .args([
                "smoke",
                target,
                "--quick",
                "--no-write",
                "--repo-root",
                &root.display().to_string(),
            ])
            .output();
        assert!(
            h_out.is_ok_and(|o| o.status.success()),
            "pulsar smoke {target} --quick --no-write failed"
        );
    }
}

fn write_synthetic_bench_fixture(tmp: &Path) {
    let exon1 = b"ACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCA";
    let intron = b"GTAAGT"
        .iter()
        .copied()
        .chain(b"T".repeat(288))
        .chain(*b"TTGCAG")
        .collect::<Vec<u8>>();
    let exon2 = b"CCGGAATTCCGGAATTGGCCAATTGGCCAATTCCGGAATTCCGGAATTGGCCAATTGGCCAATTCCGGAATTCCGGAATTGGCCAATTGGCCAATT";
    let pad = b"A".repeat(300);
    let mut ref_seq = Vec::new();
    ref_seq.extend_from_slice(&pad);
    ref_seq.extend_from_slice(exon1);
    ref_seq.extend_from_slice(&intron);
    ref_seq.extend_from_slice(exon2);
    ref_seq.extend_from_slice(&pad);

    let _ = fs::write(
        tmp.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&ref_seq)),
    );
    let _ = fs::write(
        tmp.join("genes.gtf"),
        "chr1\tENSEMBL\texon\t301\t396\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
         chr1\tENSEMBL\texon\t697\t792\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    let _ = fs::write(
        tmp.join("vars.vcf"),
        "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t320\trs1\tA\tG\t99\tPASS\t.\n",
    );
    let mut spliced_r1 = Vec::new();
    spliced_r1.extend_from_slice(&exon1[exon1.len() - 40..]);
    spliced_r1.extend_from_slice(&exon2[..40]);
    let qual = "I".repeat(80);
    let _ = fs::write(
        tmp.join("r1.fq"),
        format!(
            "@read1/1\n{}\n+\n{qual}\n",
            String::from_utf8_lossy(&spliced_r1)
        ),
    );
    let _ = fs::write(
        tmp.join("r2.fq"),
        format!(
            "@read1/2\n{}\n+\n{qual}\n",
            String::from_utf8_lossy(&exon2[..80])
        ),
    );
}

#[test]
fn cli_bench_e2e_sam_bam_fraser_and_pidx_on_synthetic_fixture() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let tmp = std::env::temp_dir().join(format!("pulsar_cli_e2e_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    write_synthetic_bench_fixture(&tmp);

    let sam_path = tmp.join("out.sam");
    let bam_path = tmp.join("out.bam");
    let fraser_path = tmp.join("fraser.tsv");
    let pidx_path = tmp.join("ref.pidx");
    let json_path = tmp.join("bench.json");

    let out = Command::new(bin)
        .args([
            "bench",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--vcf",
            &tmp.join("vars.vcf").display().to_string(),
            "--pair",
            &tmp.join("r1.fq").display().to_string(),
            &tmp.join("r2.fq").display().to_string(),
            "--primary-only",
            "--out-sam",
            &sam_path.display().to_string(),
            "--out-bam",
            &bam_path.display().to_string(),
            "--out-fraser",
            &fraser_path.display().to_string(),
            "--save-index",
            &pidx_path.display().to_string(),
            "--json",
            &json_path.display().to_string(),
        ])
        .output();

    assert!(
        out.is_ok_and(|o| o.status.success()),
        "pulsar bench E2E failed"
    );
    for p in [&sam_path, &bam_path, &fraser_path, &pidx_path, &json_path] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
    verify_long_bench_cli(bin, &tmp);
    verify_index_and_align_cli(bin, &tmp);
    let _ = fs::remove_dir_all(&tmp);
}

fn verify_index_and_align_cli(bin: &str, tmp: &Path) {
    let idx_p = tmp.join("cmd_idx.pidx");
    let idx_out = Command::new(bin)
        .args([
            "index",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--out",
            &idx_p.display().to_string(),
        ])
        .output();
    assert!(idx_out.is_ok_and(|o| o.status.success()));
    assert!(idx_p.exists());

    let sam_file = tmp.join("cmd_align.sam");
    let bam_file = tmp.join("cmd_align.bam");
    let aln_fraser = tmp.join("cmd_align_fraser.tsv");
    let aln_counts = tmp.join("cmd_align_counts.tsv");
    let aln_out = Command::new(bin)
        .args([
            "align",
            "--preset",
            "sr",
            "--threads",
            "2",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--index",
            &idx_p.display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--fq1",
            &tmp.join("r1.fq").display().to_string(),
            "--fq2",
            &tmp.join("r2.fq").display().to_string(),
            "--out-sam",
            &sam_file.display().to_string(),
            "--out-bam",
            &bam_file.display().to_string(),
            "--out-fraser",
            &aln_fraser.display().to_string(),
            "--out-counts",
            &aln_counts.display().to_string(),
        ])
        .output();
    assert!(aln_out.is_ok_and(|o| o.status.success()));
    for p in [&sam_file, &bam_file, &aln_fraser, &aln_counts] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
    let sam_text = fs::read_to_string(&sam_file).unwrap_or_default();
    assert!(sam_text.contains("@PG\tID:pulsar\tPN:pulsar\tVN:"));
    assert!(sam_text.contains("DS:config_sha256="));
    let prov_p = Path::new(&format!("{}.prov.json", sam_file.display())).to_path_buf();
    let cfg_p = Path::new(&format!("{}.config.toml", sam_file.display())).to_path_buf();
    assert!(prov_p.exists() && cfg_p.exists());
    verify_align_cli_rejects_invalid_flag_combinations(bin, tmp);
}

fn verify_align_cli_rejects_invalid_flag_combinations(bin: &str, tmp: &Path) {
    let ref_fa = tmp.join("ref.fa").display().to_string();
    let r1 = tmp.join("r1.fq").display().to_string();
    let r2 = tmp.join("r2.fq").display().to_string();
    let bad_both = Command::new(bin)
        .args([
            "align", "--fasta", &ref_fa, "--pair", &r1, &r2, "--long", &r1,
        ])
        .output();
    assert!(bad_both.is_ok_and(|o| !o.status.success()));

    let bad_long_bam = Command::new(bin)
        .args([
            "align",
            "--fasta",
            &ref_fa,
            "--long",
            &r1,
            "-o",
            &tmp.join("bad_long.bam").display().to_string(),
        ])
        .output();
    assert!(bad_long_bam.is_ok_and(|o| !o.status.success()));

    let stdout_long = Command::new(bin)
        .args(["align", "--fasta", &ref_fa, "--long", &r1])
        .output();
    assert!(stdout_long.is_ok_and(|o| o.status.success() && !o.stdout.is_empty()));
}

fn verify_long_bench_cli(bin: &str, tmp: &Path) {
    let long_json_path = tmp.join("bench_long.json");
    let phased_vcf_path = tmp.join("phased.vcf");
    let asj_tsv_path = tmp.join("asj.tsv");
    let long_out = Command::new(bin)
        .args([
            "bench",
            "--fasta",
            &tmp.join("ref.fa").display().to_string(),
            "--gtf",
            &tmp.join("genes.gtf").display().to_string(),
            "--long",
            &tmp.join("r1.fq").display().to_string(),
            "--primary-only",
            "--out-phased-vcf",
            &phased_vcf_path.display().to_string(),
            "--out-asj",
            &asj_tsv_path.display().to_string(),
            "--json",
            &long_json_path.display().to_string(),
        ])
        .output();
    assert!(
        long_out.is_ok_and(|o| o.status.success()),
        "pulsar bench --long E2E failed"
    );
    for p in [&long_json_path, &phased_vcf_path, &asj_tsv_path] {
        assert!(p.exists() && fs::metadata(p).is_ok_and(|m| m.len() > 0));
    }
}
