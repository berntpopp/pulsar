//! `--out-star-counts`, `--out-star-log` and `--mapq-unique` against stored STAR 2.7.11b output
//! (`fixtures/star/README.md`).

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures/star")
        .join(name)
}

/// Runs `align` on the fixture reads and `gtf`, and returns the contents of the files `outs`.
fn align(tag: &str, gtf: &Path, args: &[&str], outs: &[&str]) -> io::Result<Vec<String>> {
    let dir = std::env::temp_dir().join(format!("pulsar_star_{tag}_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let out = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .current_dir(&dir)
        .args(["align", "--fasta"])
        .arg(fixture("ref.fa"))
        .arg("--gtf")
        .arg(gtf)
        .arg("--pair")
        .args([fixture("R1.fq"), fixture("R2.fq")])
        .args(args)
        .output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let texts = outs.iter().map(|o| fs::read_to_string(dir.join(o)));
    let texts = texts.collect();
    fs::remove_dir_all(&dir)?;
    texts
}

/// All 12 genes in STAR's order, all three strand columns and the four `N_` rows. The log lacks
/// only STAR's time stamps and its chimeric section, and starts with a line that names pulsar.
#[test]
fn star_files_equal_the_output_of_star() -> io::Result<()> {
    let star_log = fs::read_to_string(fixture("Log.final.out"))?;
    let (_, star_log) = star_log.split_once("\n\n").expect("time stamps first");
    let (star_log, _) = star_log.split_once("CHIMERIC READS:").expect("chimeric");
    let files = ["ReadsPerGene.out.tab", "Log.final.out"];
    for threads in ["1", "4"] {
        let args = ["--out-star-counts", files[0], "--out-star-log", files[1]];
        // Options of other tables change nothing here.
        let other = ["--library-strand", "reverse", "-t", threads];
        let got = align(
            threads,
            &fixture("genes.gtf"),
            &[args, other].concat(),
            &files,
        )?;
        assert_eq!(got[0], fs::read_to_string(fixture(files[0]))?);
        let (by, log) = got[1].split_once('\n').expect("lines");
        assert!(by.contains("Written by |\tpulsar, not STAR"), "{by}");
        assert_eq!(log, star_log.trim_end_matches(' '));
    }
    Ok(())
}

/// STAR gives one row to a gene id that is used on two chromosomes: here `G7 12 12 9`.
#[test]
fn a_gene_id_on_two_chromosomes_is_one_row() -> io::Result<()> {
    let gtf = fs::read_to_string(fixture("genes.gtf"))?.replace("\"G11", "\"G7");
    let path = std::env::temp_dir().join(format!("pulsar_star_{}.gtf", std::process::id()));
    fs::write(&path, gtf)?;
    let got = align("dup", &path, &["--out-star-counts", "c"], &["c"])?.remove(0);
    fs::remove_file(&path)?;
    let g7: Vec<_> = got.lines().filter(|l| l.starts_with("G7\t")).collect();
    assert_eq!(g7, ["G7\t12\t12\t9"]);
    Ok(())
}

#[test]
fn mapq_unique_changes_exactly_the_records_with_nh_1() -> io::Result<()> {
    let sam = |tag: &str, args: &[&str]| -> io::Result<Vec<Vec<String>>> {
        let text = align(
            tag,
            &fixture("genes.gtf"),
            &[args, &["-o", "o.sam"]].concat(),
            &["o.sam"],
        )?
        .remove(0);
        let rows = text.lines().filter(|l| !l.starts_with('@'));
        Ok(rows
            .map(|l| l.split('\t').map(str::to_owned).collect())
            .collect())
    };
    let (default, star) = (sam("mq", &[])?, sam("mq255", &["--mapq-unique", "255"])?);
    let mut unique = 0;
    for (mut d, s) in default.into_iter().zip(star) {
        if d.iter().any(|f| f == "NH:i:1") {
            unique += 1;
            assert_ne!(d[4], "255");
            "255".clone_into(&mut d[4]);
        }
        assert_eq!(d, s);
    }
    assert_eq!(unique, 2 * 83); // STAR: 83 uniquely mapped pairs
    Ok(())
}
