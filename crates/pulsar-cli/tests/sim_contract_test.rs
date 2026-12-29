//! Contract with `pulsar-sim` (v0.2.6): the PULSAR tables its scorers read have the columns they look up.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Columns of `align --out-fraser` read by `pulsar-sim score-junction-counts` (first six) and
/// `score-outliers --format pulsar-fraser` (`sim-score`: `junction_score.rs`, `cohort_score.rs`).
const FRASER: [&str; 7] = [
    "sample_id",
    "chrom",
    "donor_0b",
    "acceptor_0b",
    "n_split",
    "u_nonsplit",
    "p_value",
];
/// Columns of `align --out-counts` read by `pulsar-sim score-counts` (`cohort_score.rs`).
const COUNTS: [&str; 2] = ["gene_id", "raw_fragments"];

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

#[test]
fn align_tables_have_the_columns_pulsar_sim_reads() {
    let golden = repo_root().join("fixtures/golden");
    let tmp = std::env::temp_dir().join(format!("pulsar_sim_contract_{}", std::process::id()));
    fs::create_dir_all(&tmp).expect("create temp dir");
    let (fraser, counts) = (tmp.join("fraser.tsv"), tmp.join("counts.tsv"));
    let status = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .args(["align", "--preset", "sr", "--threads", "2", "--fasta"])
        .arg(golden.join("reference.fa"))
        .arg("--gtf")
        .arg(golden.join("transcripts.gtf"))
        .arg("--pair")
        .arg(golden.join("sr/R1.fq.gz"))
        .arg(golden.join("sr/R2.fq.gz"))
        .arg("-o")
        .arg(tmp.join("out.sam"))
        .arg("--out-fraser")
        .arg(&fraser)
        .arg("--out-counts")
        .arg(&counts)
        .output()
        .expect("run pulsar align");
    assert!(status.status.success(), "{status:?}");
    for (path, wanted) in [(&fraser, &FRASER[..]), (&counts, &COUNTS[..])] {
        let text = fs::read_to_string(path).expect("read table");
        let header: Vec<&str> = text.lines().next().unwrap_or("").split('\t').collect();
        for col in wanted {
            assert!(header.contains(col), "{} lost column {col}", path.display());
        }
        assert!(text.lines().count() > 1, "{} is empty", path.display());
    }
    let _ = fs::remove_dir_all(&tmp);
}

/// With a `pulsar-sim` checkout at hand, its scorers must still look up the names pinned above.
/// Not gated on `PULSAR_REQUIRE_DATA=1` because `scripts/fetch_data.py` does not clone `pulsar-sim`;
/// set `PULSAR_REQUIRE_SIM=1` to make a missing sibling checkout fail.
#[test]
fn pulsar_sim_checkout_still_reads_the_pinned_columns() {
    let sim = std::env::var_os("PULSAR_SIM_DIR")
        .map_or_else(|| repo_root().join("../pulsar-sim"), PathBuf::from);
    if !sim.join("crates/sim-score/src").exists() {
        assert!(
            std::env::var("PULSAR_REQUIRE_SIM").as_deref() != Ok("1"),
            "PULSAR_REQUIRE_SIM=1 set, but {} is missing",
            sim.display()
        );
        return;
    }
    let mut src = String::new();
    for file in ["cohort_score.rs", "junction_score.rs"] {
        src += &fs::read_to_string(sim.join("crates/sim-score/src").join(file)).expect("read");
    }
    for col in FRASER.iter().chain(&COUNTS) {
        assert!(
            src.contains(&format!("col(\"{col}\")")),
            "pulsar-sim no longer reads {col}: update this contract"
        );
    }
}
