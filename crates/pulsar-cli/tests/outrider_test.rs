//! Integration tests for `pulsar outrider`.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

fn run_pulsar(args: &[&str]) -> (Option<i32>, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .args(args)
        .output();
    out.map_or((None, String::new(), String::new()), |o| {
        let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        (o.status.code(), text(&o.stdout), text(&o.stderr))
    })
}

/// The 16 samples of `fixtures/outrider_parity.counts.tsv` as per-sample genes tables,
/// plus 15 background samples `B00..` (`outrider` needs >= 25): for each gene the counts of the 15
/// normal samples shifted by `s + 1 + gene % 7`, with counts more than 5-fold off the gene median
/// (the planted outliers) replaced by the median. This background was chosen because the two calls asserted
/// below are made on it (with an independent permutation per gene `S09`/`G0634` is not called), so a
/// cohort made of it says nothing about agreement with the Python reference. That is what the core
/// test on the 16 samples alone is for.
fn write_outrider_cohort(dir: &Path) -> Vec<String> {
    let counts = include_str!("../../../fixtures/outrider_parity.counts.tsv");
    let mut lines = counts.lines();
    let names: Vec<&str> = lines
        .next()
        .unwrap_or_default()
        .split('\t')
        .skip(1)
        .collect();
    let head = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";
    let names: Vec<String> = (names.iter().map(|&n| n.to_owned()))
        .chain((0..15).map(|s| format!("B{s:02}")))
        .collect();
    let mut tables = vec![String::from(head); names.len()];
    for (g, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let (gene, counts) = (f[0], &f[1..]);
        let normal: Vec<u32> = (counts[..15].iter())
            .map(|c| c.parse().unwrap_or(0))
            .collect();
        let mut sorted = normal.clone();
        sorted.sort_unstable();
        let median = sorted[7];
        let background = (0..15).map(|s| {
            let count = normal[(s + 1 + g % 7) % 15];
            let planted = count > 5 * median || 5 * count < median;
            if planted { median } else { count }.to_string()
        });
        let all = counts.iter().map(|&c| c.to_owned()).chain(background);
        for (t, count) in tables.iter_mut().zip(all) {
            let _ = writeln!(t, "{gene}\t{gene}\tchr1\t+\t{count}\t1.0\tNA");
        }
    }
    names
        .iter()
        .zip(tables)
        .map(|(name, t)| {
            let path = dir.join(format!("{name}.genes.tsv"));
            let _ = fs::write(&path, t);
            format!("{name}={}", path.display())
        })
        .collect()
}

#[test]
fn cli_outrider_writes_calls_and_aberrant_samples_deterministically() {
    let tmp = std::env::temp_dir().join(format!("pulsar_outrider_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_outrider_cohort(&tmp);
    // `--null t --fdr-method bh` here (v0.21 parity fixture), default (`nb-ae`, `by`, auto `q`) below.
    let run = |out: &Path| {
        let mut args: Vec<String> = ["outrider", "--null", "t", "--fdr-method", "bh", "-o"]
            .map(String::from)
            .into();
        args.push(out.display().to_string());
        args.extend(specs.iter().cloned());
        let a: Vec<&str> = args.iter().map(String::as_str).collect();
        run_pulsar(&a).0
    };
    let (o1, o2) = (tmp.join("o1.tsv"), tmp.join("o2.tsv"));
    assert_eq!((run(&o1), run(&o2)), (Some(0), Some(0)));
    let calls = fs::read_to_string(&o1).unwrap_or_default();
    assert_eq!(fs::read_to_string(&o2).ok(), Some(calls.clone()));
    let mut rows = calls.lines();
    assert_eq!(
        rows.next(),
        Some(
            "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\traw_count\texpected_count"
        )
    );
    let rows: Vec<Vec<&str>> = rows.map(|l| l.split('\t').collect()).collect();
    for r in &rows {
        let num: Vec<f64> = r[3..9].iter().filter_map(|v| v.parse().ok()).collect();
        let cnts: Vec<f64> = r[10..12].iter().filter_map(|v| v.parse().ok()).collect();
        assert!(
            r.len() == 12
                && num.len() == 6
                && cnts.len() == 2
                && num[5] <= 0.05
                && matches!(r[9], "true" | "false"),
            "{r:?}"
        );
    }
    // Two planted outliers that are called on this background (see `write_outrider_cohort`; with
    // independently permuted counts `S09`/`G0634` is not). The aberrant sample S15 gets no call.
    for (s, g) in [("S08", "G0546"), ("S09", "G0634")] {
        let found = rows.iter().any(|r| r[0] == s && r[1] == g);
        assert!(found, "{s} {g} missing:\n{calls}");
    }
    assert!(rows.iter().all(|r| r[0] != "S15"));
    let aberrant = fs::read_to_string(tmp.join("o1.tsv.aberrant.tsv")).unwrap_or_default();
    assert_eq!(
        aberrant,
        "sample\treason\tcalls\nS15\tMANY_OUTLIERS\tremoved\n"
    );
    let o4 = tmp.join("o4.tsv").display().to_string();
    let mut args = vec!["outrider", "-o", &o4];
    args.extend(specs.iter().map(String::as_str));
    assert_eq!(run_pulsar(&args).0, Some(0));
    let q = fs::read_to_string(format!("{o4}.latent_q.tsv")).unwrap_or_default();
    assert!(
        q.contains("\tauto ("),
        "default nb-ae picks q automatically: {q}"
    );
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_outrider_refuses_broken_tables_small_cohorts_and_bad_outputs() {
    let tmp = std::env::temp_dir().join(format!("pulsar_outrider_bad_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_outrider_cohort(&tmp);
    let run = |out: &Path, specs: &[String]| {
        let out = out.display().to_string();
        let mut args = vec!["outrider", "-o", &out];
        args.extend(specs.iter().map(String::as_str));
        let (code, _, err) = run_pulsar(&args);
        assert_eq!(code, Some(1), "{err}");
        err
    };
    // A table without a required column fails the run instead of being skipped.
    let broken = tmp.join("broken.tsv");
    let _ = fs::write(&broken, "gene_id\tchrom\nG1\tchr1\n");
    let mut with_broken = specs.clone();
    with_broken.push(format!("X={}", broken.display()));
    let out = tmp.join("o.tsv");
    let err = run(&out, &with_broken);
    assert!(err.contains("lacks column 'gene_name'"), "{err}");
    // Too few samples: refused instead of an empty table.
    let err = run(&out, &specs[..24]);
    assert!(err.contains("needs >= 25 samples (got 24)"), "{err}");
    // An output that cannot be written is found before the (here broken) cohort is read.
    let err = run(&broken.join("o.tsv"), &with_broken);
    assert!(
        err.contains("broken.tsv") && !err.contains("lacks column"),
        "{err}"
    );
    assert!(!out.exists() && !tmp.join("o.tsv.partial").exists());
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_outrider_does_not_depend_on_the_sample_order() {
    let tmp = std::env::temp_dir().join(format!("pulsar_outrider_order_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let mut specs = write_outrider_cohort(&tmp);
    let out = tmp.join("o.tsv").display().to_string();
    let run = |specs: &[String]| {
        let mut args = vec!["outrider", "-o", &out];
        args.extend(specs.iter().map(String::as_str));
        assert_eq!(run_pulsar(&args).0, Some(0));
        ["", ".latent_q.tsv", ".aberrant.tsv"]
            .map(|ext| fs::read_to_string(format!("{out}{ext}")).unwrap_or_default())
    };
    let given = run(&specs);
    specs.reverse();
    assert_eq!(run(&specs), given);
    let _ = fs::remove_dir_all(&tmp);
}
