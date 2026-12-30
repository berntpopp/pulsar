//! CLI integration tests for `pulsar splice-screen --gene-panel <bed>`.

use std::fs;
use std::path::Path;

use pulsar_core::index::rayon::ThreadPoolBuilder;

use super::{execute_splice_screen, parse_splice_screen_args};
use crate::CliError;

fn write_panel_cohort(dir: &Path) -> Vec<String> {
    let header = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
    (0..100u32)
        .map(|s| {
            let (sp, u) = if s == 0 { (12, 8) } else { (0, 18) };
            let path = dir.join(format!("S{s:03}.tsv"));
            let jac = f64::from(sp) / f64::from(sp + u);
            let row = format!(
                "{header}chr1\t1200\t1500\t+\t60\t20\t0.750000\n\
                 chr1\t2000\t2500\t+\t{sp}\t{u}\t{jac:.6}\n"
            );
            let _ = fs::write(&path, row);
            format!("S{s:03}={}", path.display())
        })
        .collect()
}

fn run_panel_cli(
    specs: &[String],
    threads: usize,
    out: &Path,
    panel_bed: Option<&Path>,
) -> Result<(), CliError> {
    let mut args = vec![
        String::from("-o"),
        out.display().to_string(),
        String::from("--latent-q"),
        String::from("1"),
    ];
    if let Some(b) = panel_bed {
        args.extend([String::from("--gene-panel"), b.display().to_string()]);
    }
    args.extend_from_slice(&specs[..5]);
    for p in &specs[5..] {
        args.extend([String::from("--panel"), p.clone()]);
    }
    let cli = parse_splice_screen_args(&args).expect("parse");
    ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("pool")
        .install(|| execute_splice_screen(&cli))
}

#[test]
fn cli_gene_panel_detects_low_cov_and_keeps_main_byte_identical() {
    let dir = std::env::temp_dir().join(format!("pulsar_ss_panel_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    let _ = fs::create_dir_all(&dir);
    let specs = write_panel_cohort(&dir);
    let bed = dir.join("exon_panel.bed");
    // Exon-capture BED touching (2000, 2500) at exon boundaries [1900, 2000) and [2500, 2600).
    let _ = fs::write(
        &bed,
        "# panel\nchr1\t1900\t2000\tEX1\nchr1\t2500\t2600\tEX2\n",
    );
    let bad_bed = dir.join("mismatch.bed");
    let _ = fs::write(&bad_bed, "NC_000099.1\t100\t200\tMISS\n");

    assert!(run_panel_cli(&specs, 1, &dir.join("plain.tsv"), None).is_ok());
    assert!(run_panel_cli(&specs, 1, &dir.join("panel_1t.tsv"), Some(&bed)).is_ok());
    assert!(run_panel_cli(&specs, 16, &dir.join("panel_16t.tsv"), Some(&bed)).is_ok());

    assert!(!dir.join("plain.tsv.panel.tsv").exists());
    let plain = fs::read(dir.join("plain.tsv")).expect("plain");
    assert_eq!(plain, fs::read(dir.join("panel_1t.tsv")).expect("1t"));
    assert_eq!(plain, fs::read(dir.join("panel_16t.tsv")).expect("16t"));

    let p1 = fs::read_to_string(dir.join("panel_1t.tsv.panel.tsv")).expect("p1");
    let p16 = fs::read_to_string(dir.join("panel_16t.tsv.panel.tsv")).expect("p16");
    assert_eq!(p1, p16, "1T == 16T determinism on .panel.tsv");
    assert!(
        p1.lines()
            .any(|l| l.starts_with("S000\tchr1\t2000\t2500\t+\t12\t20\t")),
        "expected low-coverage outlier in .panel.tsv:\n{p1}"
    );

    let err = run_panel_cli(&specs, 1, &dir.join("bad.tsv"), Some(&bad_bed))
        .expect_err("0-contig BED mismatch must fail")
        .to_string();
    assert!(err.contains("0 BED intervals matched"), "{err}");
    assert!(!dir.join("bad.tsv").exists() && !dir.join("bad.tsv.partial").exists());
    assert!(run_panel_cli(&specs, 1, &dir.join("miss.tsv"), Some(&dir.join("no.bed"))).is_err());
    let _ = fs::remove_dir_all(&dir);
}
