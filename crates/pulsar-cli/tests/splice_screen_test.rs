//! Integration tests for `pulsar splice-screen` on a synthetic `--out-fraser` cohort.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

/// `n` synthetic `--out-fraser` tables: 6 junctions, sample 0 skips junctions 0-2 (split 15 vs ~90).
fn write_fraser_cohort(dir: &Path, n: u32) -> Vec<String> {
    let head = "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\n";
    (0..n)
        .map(|s| {
            let mut tsv = String::from(head);
            for j in 0..6u32 {
                let split = if s == 0 && j < 3 {
                    15
                } else {
                    88 + (s * 7 + j) % 5
                };
                let (don, u) = (10_000 + j * 1_000, 10);
                let jac = f64::from(split) / f64::from(split + u);
                let (acc, denom) = (don + 500, split + u);
                let _ = writeln!(
                    tsv,
                    "S{s:03}\tchr1\t{don}\t{acc}\t+\t{split}\t{u}\t{denom}\t{jac:.6}"
                );
            }
            let path = dir.join(format!("S{s:03}.fraser.tsv"));
            let _ = fs::write(&path, tsv);
            format!("S{s:03}={}", path.display())
        })
        .collect()
}

#[test]
fn cli_splice_screen_gates_by_cohort_size() {
    let bin = env!("CARGO_BIN_EXE_pulsar");
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_screen_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_fraser_cohort(&tmp, 100);
    let out = tmp.join("screen.tsv");
    let run = |args: Vec<String>| {
        Command::new(bin)
            .args(["splice-screen", "--null", "loo-bb"])
            .args(["-o", &out.display().to_string()])
            .args(args)
            .output()
    };
    // N = 24 without a panel: refused.
    let small = run(specs[..24].to_vec());
    assert!(small.is_ok_and(
        |o| !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--panel")
    ));
    // N = 40: ranks, not calls; --top-k 2 keeps 2 of sample 0's 3 outliers.
    let mut args = specs[..40].to_vec();
    args.extend([String::from("--top-k"), String::from("2")]);
    assert!(run(args).is_ok_and(|o| o.status.success()));
    let ranks = fs::read_to_string(&out).unwrap_or_default();
    assert!(
        ranks.starts_with("sample\t")
            && ranks
                .lines()
                .next()
                .is_some_and(|h| h.ends_with("\trank\tn_split_ambiguous"))
    );
    assert!(
        ranks
            .lines()
            .nth(1)
            .is_some_and(|l| l.starts_with("S000\tchr1\t10000\t10500\t"))
    );
    let s0: Vec<&str> = ranks.lines().filter(|l| l.starts_with("S000\t")).collect();
    assert_eq!(s0.len(), 2);
    assert!(s0[0].ends_with("\t1\tNA") && s0[1].ends_with("\t2\tNA"));
    // 20 reported + 80 panel = 100: BH-FDR calls on the reported samples only.
    let mut args = specs[..20].to_vec();
    for p in &specs[20..] {
        args.extend([String::from("--panel"), p.clone()]);
    }
    assert!(run(args).is_ok_and(|o| o.status.success()));
    let calls = fs::read_to_string(&out).unwrap_or_default();
    assert!(
        calls
            .lines()
            .next()
            .is_some_and(|h| h.ends_with("\tpadj_fdr\tn_split_ambiguous"))
    );
    assert!(
        calls
            .lines()
            .nth(1)
            .is_some_and(|l| l.starts_with("S000\tchr1\t10000\t10500\t"))
    );
    assert!(!calls.contains("S020"));
    let summary = fs::read_to_string(tmp.join("screen.tsv.samples.tsv")).unwrap_or_default();
    assert_eq!(summary.lines().count(), 21);
    assert!(summary.contains("S000\t3\tPASS"));
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_all_writes_every_tested_cell() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_all_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let out = tmp.join("o.tsv");
    let mut args = ["--null", "loo-bb", "-o"].map(String::from).to_vec();
    args.push(out.display().to_string());
    for (i, p) in write_fraser_cohort(&tmp, 100).into_iter().enumerate() {
        args.extend((i >= 20).then(|| String::from("--panel")));
        args.push(p);
    }
    let run = |args: &[String]| {
        let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
            .arg("splice-screen")
            .args(args)
            .output();
        assert!(o.is_ok_and(|o| o.status.success()));
        fs::read_to_string(&out).unwrap_or_default()
    };
    let calls = run(&args);
    args.push(String::from("--all"));
    let all = run(&args);
    // One row per tested cell (20 reported x 6 junctions); default rows reappear verbatim (same p/padj).
    assert_eq!(all.lines().count(), 1 + 20 * 6);
    assert!(calls.lines().count() > 1, "{calls}");
    assert!(calls.lines().all(|c| all.lines().any(|l| l == c)), "{all}");
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_gz_output_decompresses_to_the_plain_bytes() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_gz_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_fraser_cohort(&tmp, 100);
    let run = |name: &str| {
        let out = tmp.join(name);
        let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
            .arg("splice-screen")
            .args([
                "--null",
                "loo-bb",
                "--all",
                "-o",
                &out.display().to_string(),
            ])
            .args(&specs)
            .output();
        assert!(o.is_ok_and(|o| o.status.success()));
        fs::read(&out).unwrap_or_default()
    };
    let gz = run("a.tsv.gz");
    let mut text = Vec::new();
    let read = std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&gz[..]), &mut text);
    assert!(read.is_ok() && text == run("a.tsv"));
    let _ = fs::remove_dir_all(&tmp);
}

/// `n` noisy `--out-fraser` tables with `junctions` junctions (LCG split ~U[60, 100), `u` ~U[5, 25));
/// sample 0 skips junctions 0-2 (split 15).
fn write_noisy_cohort(dir: &Path, n: u32, junctions: u32) -> Vec<String> {
    let head = "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\n";
    let mut x = 0x5eed_u64;
    let mut next = |m: u64| {
        x = x
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from((x >> 33) % m).unwrap_or(0)
    };
    (0..n)
        .map(|s| {
            let mut tsv = String::from(head);
            for j in 0..junctions {
                let (noise, u) = (next(40), 5 + next(20));
                let split = if s == 0 && j < 3 { 15 } else { 60 + noise };
                let (don, denom) = (10_000 + j * 1_000, split + u);
                let jac = f64::from(split) / f64::from(denom);
                let _ = writeln!(
                    tsv,
                    "S{s:03}\tchr1\t{don}\t{}\t+\t{split}\t{u}\t{denom}\t{jac:.6}",
                    don + 500
                );
            }
            let path = dir.join(format!("S{s:03}.fraser.tsv"));
            let _ = fs::write(&path, tsv);
            format!("S{s:03}={}", path.display())
        })
        .collect()
}

#[test]
fn cli_splice_screen_bb_ae_calls_the_planted_skips_deterministically() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_bbae_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let out = tmp.join("o.tsv");
    let mut args = vec![String::from("-o"), out.display().to_string()];
    args.extend(["--null", "bb-ae", "--latent-q", "2"].map(String::from));
    for (i, p) in write_noisy_cohort(&tmp, 100, 200).into_iter().enumerate() {
        args.extend((i >= 20).then(|| String::from("--panel")));
        args.push(p);
    }
    let run = |args: &[String]| {
        let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
            .arg("splice-screen")
            .args(args)
            .output();
        assert!(o.is_ok_and(|o| o.status.success()));
        fs::read_to_string(&out).unwrap_or_default()
    };
    let calls = run(&args);
    assert_eq!(calls, run(&args));
    // Calls are planted cells only (sample S000, donors 10000-12000).
    let called: Vec<(&str, &str)> = calls
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').next().zip(l.split('\t').nth(2)))
        .collect();
    let planted = |c: &(&str, &str)| c.0 == "S000" && ["10000", "11000", "12000"].contains(&c.1);
    assert!(!called.is_empty() && called.iter().all(planted), "{calls}");
    args.push(String::from("--all"));
    assert_eq!(run(&args).lines().count(), 1 + 20 * 200);
    let _ = fs::remove_dir_all(&tmp);
}

/// `pulsar splice-screen --latent-q 2 <extra> -o <out>` (the default bb-ae null) over the noisy
/// cohort (`n` samples, the first `reported` reported); returns the output text.
fn run_bb_ae(tmp: &Path, (n, reported): (u32, usize), extra: &[&str]) -> String {
    let out = tmp.join("o.tsv");
    let mut args: Vec<String> = ["--latent-q", "2", "-o"].map(String::from).to_vec();
    args.push(out.display().to_string());
    args.extend(extra.iter().map(|s| (*s).to_owned()));
    for (i, p) in write_noisy_cohort(tmp, n, 200).into_iter().enumerate() {
        args.extend((i >= reported).then(|| String::from("--panel")));
        args.push(p);
    }
    let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .arg("splice-screen")
        .args(&args)
        .output();
    assert!(o.is_ok_and(|o| o.status.success()));
    fs::read_to_string(&out).unwrap_or_default()
}

#[test]
fn cli_splice_screen_bb_ae_rank_mode_keeps_top_k_per_sample() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_bbrank_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let text = run_bb_ae(&tmp, (40, 10), &["--top-k", "3"]);
    let mut lines = text.lines();
    assert!(
        lines
            .next()
            .is_some_and(|h| h.ends_with("\trank\tn_split_ambiguous")),
        "{text}"
    );
    let mut per = std::collections::BTreeMap::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let n = per.entry(f[0].to_owned()).or_insert(0usize);
        *n += 1;
        // these tables have no count of ambiguous reads
        assert_eq!(f[f.len() - 2..], [n.to_string().as_str(), "NA"], "{l}");
    }
    assert!(
        per.values().all(|&n| n <= 3) && per.contains_key("S000"),
        "{per:?}"
    );
    assert!(
        per.keys().all(|s| s.as_str() < "S010"),
        "panel samples are not reported"
    );
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_bb_ae_bh_calls_include_the_by_calls() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_bbbh_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let by = run_bb_ae(&tmp, (100, 20), &["--all"]);
    let bh = run_bb_ae(&tmp, (100, 20), &["--all", "--fdr-method", "bh"]);
    let padj = |text: &str| -> Vec<(String, f64)> {
        text.lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                Some((f[..10].join("\t"), f.get(10)?.parse().ok()?))
            })
            .collect()
    };
    let (by, bh) = (padj(&by), padj(&bh));
    assert_eq!(by.len(), 20 * 200);
    // Same cells and p; BH padj <= BY padj, with at least one strictly smaller.
    assert!(by.iter().zip(&bh).all(|(y, h)| y.0 == h.0 && h.1 <= y.1));
    assert!(by.iter().zip(&bh).any(|(y, h)| h.1 < y.1));
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_bb_ae_without_testable_junctions_fails_naming_loo_bb() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_shallow_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let head = "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\n";
    // 30 shallow samples: 12 split reads per junction, below the bb-ae `k >= 20` filter.
    let specs: Vec<String> = (0..30)
        .map(|s| {
            let path = tmp.join(format!("S{s:02}.fraser.tsv"));
            let _ = fs::write(
                &path,
                format!("{head}S{s:02}\tchr1\t1000\t1500\t+\t12\t4\t16\t0.75\n"),
            );
            format!("S{s:02}={}", path.display())
        })
        .collect();
    let out = tmp.join("o.tsv");
    let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .args(["splice-screen", "-o", &out.display().to_string()])
        .args(&specs)
        .output();
    assert!(o.is_ok_and(
        |o| !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--null loo-bb")
    ));
    assert!(!out.exists(), "no header-only output");
    assert!(
        !tmp.join("o.tsv.partial").exists(),
        "checked before the output is opened"
    );
    let _ = fs::remove_dir_all(&tmp);
}

/// Runs `pulsar splice-screen <args>`; returns (exit success, stderr).
fn run_screen(args: &[String]) -> (bool, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
        .arg("splice-screen")
        .args(args)
        .output();
    o.map_or((false, String::new()), |o| {
        (
            o.status.success(),
            String::from_utf8_lossy(&o.stderr).into_owned(),
        )
    })
}

#[test]
fn cli_splice_screen_warns_about_tables_of_an_older_version() {
    let tmp = std::env::temp_dir().join(format!("pulsar_ss_old_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let mut args = ["--null", "loo-bb", "-o"].map(String::from).to_vec();
    args.push(tmp.join("o.tsv").display().to_string());
    args.extend(write_fraser_cohort(&tmp, 30));
    let warned = |args: &[String]| {
        let (ok, err) = run_screen(args);
        assert!(ok, "{err}");
        err.contains("29 of 30 tables have no column 'paralog_group'")
    };
    assert!(!warned(&args), "all tables are old");
    let new = tmp.join("S000.fraser.tsv");
    let text = fs::read_to_string(&new).unwrap_or_default();
    let rows: Vec<String> = text.lines().map(|l| format!("{l}\t.\n")).collect();
    let _ = fs::write(
        &new,
        rows.concat().replacen("\t.\n", "\tparalog_group\n", 1),
    );
    assert!(warned(&args), "one table is new");
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_default_picks_latent_q_automatically() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_autoq_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let out = tmp.join("o.tsv");
    let mut args: Vec<String> = ["--top-k", "1", "-o"].map(String::from).to_vec();
    args.push(out.display().to_string());
    args.extend(write_noisy_cohort(&tmp, 40, 600));
    let (ok, err) = run_screen(&args);
    assert!(
        ok && err.contains("Gavish-Donoho"),
        "q comes from the search: {err}"
    );
    // S000's top-ranked cell is one of its three planted skips (donors 10000-12000).
    let text = fs::read_to_string(&out).unwrap_or_default();
    let top: Vec<&str> = text.lines().filter(|l| l.starts_with("S000\t")).collect();
    let donor = top.first().and_then(|l| l.split('\t').nth(2)).unwrap_or("");
    assert!(
        top.len() == 1 && ["10000", "11000", "12000"].contains(&donor),
        "{text}"
    );
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_errors_name_the_bad_spec_and_the_bad_table() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_errs_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let out = [String::from("-o"), tmp.join("o.tsv").display().to_string()];
    let (ok, err) = run_screen(&[&out[..], &[String::from("no_equals.tsv")]].concat());
    assert!(!ok && err.contains("got 'no_equals.tsv'"), "{err}");
    let bad = tmp.join("BAD.fraser.tsv");
    let _ = fs::write(&bad, "sample_id\tchrom\tdonor_0b\nBAD\tchr1\t10\n");
    let mut specs = write_fraser_cohort(&tmp, 30);
    specs.push(format!("BAD={}", bad.display()));
    let (ok, err) = run_screen(&[&out[..], &specs].concat());
    assert!(!ok && err.contains(&bad.display().to_string()), "{err}");
    let cols = "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tn_total";
    let row = "BAD\tchr1\t10000\t10500\t+\t33\t7\t40\t0.825\t34";
    let _ = fs::write(&bad, format!("{cols}\tjaccard\tn_split_ambiguous\n{row}\n"));
    let (ok, err) = run_screen(&[&out[..], &specs].concat());
    assert!(!ok && err.contains("n_split_ambiguous (more than"), "{err}");
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_splice_screen_calls_a_private_junction_and_flags_an_empty_sample() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_private_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    // 100 samples with data: S007 does not count towards the size that FDR calls need.
    let mut specs = write_noisy_cohort(&tmp, 101, 60);
    // Junction 1 kb upstream of the others: 60 of 70 reads in S005, no split read elsewhere.
    for s in 0..101 {
        let path = tmp.join(format!("S{s:03}.fraser.tsv"));
        let (split, unsplit) = if s == 5 { (60, 10) } else { (0, 70) };
        let mut text = fs::read_to_string(&path).unwrap_or_default();
        let _ = writeln!(
            text,
            "S{s:03}\tchr1\t9000\t9500\t+\t{split}\t{unsplit}\t70\t{:.6}",
            f64::from(split) / 70.0
        );
        let _ = fs::write(&path, text);
    }
    // S007: a header-only table.
    let head = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
    let _ = fs::write(tmp.join("S007.fraser.tsv"), head);
    // The output directory is created.
    let out = tmp.join("new/dir/o.tsv");
    let mut args = vec![String::from("-o"), out.display().to_string()];
    args.append(&mut specs);
    let (ok, err) = run_screen(&args);
    assert!(ok, "{err}");
    assert!(err.contains("sample 'S007' is NO_DATA"), "{err}");
    let calls = fs::read_to_string(&out).unwrap_or_default();
    let private = |l: &str| l.starts_with("S005\tchr1\t9000\t9500\t+\t60\t70\t");
    assert!(calls.lines().any(private), "{calls}");
    let summary = fs::read_to_string(tmp.join("new/dir/o.tsv.samples.tsv")).unwrap_or_default();
    assert!(
        summary.starts_with("sample\tcalls\tqc\ttested\n"),
        "{summary}"
    );
    assert!(summary.contains("\nS007\t0\tNO_DATA\t0\n"), "{summary}");
    assert!(summary.contains("\nS005\t1\tPASS\t61\n"), "{summary}");
    let _ = fs::remove_dir_all(&tmp);
}

/// Empty the tables of `samples`.
fn empty_tables(dir: &Path, samples: std::ops::Range<usize>) {
    let head = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n";
    for s in samples {
        let _ = fs::write(dir.join(format!("S{s:03}.fraser.tsv")), head);
    }
}

#[test]
fn cli_splice_screen_counts_only_samples_with_data() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_empty_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_noisy_cohort(&tmp, 101, 60);
    let out = tmp.join("o.tsv");
    let run = |n: usize| {
        let mut args = vec![String::from("-o"), out.display().to_string()];
        args.extend_from_slice(&specs[..n]);
        run_screen(&args)
    };
    // 25 samples of which one is empty: too few, and the message names it.
    empty_tables(&tmp, 3..4);
    let (ok, err) = run(25);
    assert!(
        !ok && err.contains("(got 24)") && err.contains("S003"),
        "{err}"
    );
    // 101 samples of which two are empty: ranks, not FDR calls.
    empty_tables(&tmp, 4..5);
    let (ok, err) = run(101);
    assert!(
        ok && err.contains("2 of 101 samples have no testable junction"),
        "{err}"
    );
    let head = fs::read_to_string(&out).unwrap_or_default();
    assert!(
        head.lines()
            .next()
            .is_some_and(|h| h.ends_with("\trank\tn_split_ambiguous"))
    );
    // More than a quarter empty: no junction passes the 25 % quantile, the message says why.
    empty_tables(&tmp, 5..15);
    let (ok, err) = run(40);
    assert!(
        !ok && err.contains("remove them: S003, S004") && err.contains("S014"),
        "{err}"
    );
    let _ = fs::remove_dir_all(&tmp);
}

/// Tables with contigs `1`, `2` add nothing to a background with `chr1`, `chr2`: 101 samples of which
/// ten are named that way are 91, and a panel can be affected as well as the reported samples.
#[test]
fn cli_splice_screen_counts_only_samples_with_tested_junctions() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_contigs_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_noisy_cohort(&tmp, 101, 60);
    for s in 91..101 {
        let path = tmp.join(format!("S{s:03}.fraser.tsv"));
        let text = fs::read_to_string(&path).unwrap_or_default();
        let _ = fs::write(&path, text.replace("\tchr1\t", "\t1\t"));
    }
    let out = tmp.join("o.tsv");
    for null in ["bb-ae", "loo-bb"] {
        for reported in [101, 60] {
            let mut args = vec![String::from("-o"), out.display().to_string()];
            args.extend(["--null", null].map(String::from));
            args.extend_from_slice(&specs[..reported]);
            for p in &specs[reported..] {
                args.extend([String::from("--panel"), p.clone()]);
            }
            let (ok, err) = run_screen(&args);
            let named = "10 of 101 samples have no testable junction in common with the cohort";
            assert!(
                ok && err.contains(named) && err.contains("S091, S092") && err.contains("S100"),
                "{null}, {reported} reported: {err}"
            );
            let table = fs::read_to_string(&out).unwrap_or_default();
            assert!(
                table
                    .lines()
                    .next()
                    .is_some_and(|h| h.ends_with("\trank\tn_split_ambiguous"))
            );
        }
    }
    let _ = fs::remove_dir_all(&tmp);
}

/// In a cohort that only gets ranks the sample table still shows the failed libraries.
#[test]
fn cli_splice_screen_marks_failed_libraries_that_the_model_adapts_to() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_apart_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_noisy_cohort(&tmp, 40, 600);
    // S011 and S023: half of the split reads of every third junction are unsplit.
    for s in [11, 23] {
        let path = tmp.join(format!("S{s:03}.fraser.tsv"));
        let text = fs::read_to_string(&path).unwrap_or_default();
        let failed: Vec<String> = (text.lines().enumerate())
            .map(|(i, l)| {
                let mut f: Vec<String> = l.split('\t').map(String::from).collect();
                if let (1, Ok(split), Ok(unsplit)) =
                    (i % 3, f[5].parse::<u32>(), f[6].parse::<u32>())
                {
                    (f[5], f[6]) = (
                        (split >> 1).to_string(),
                        (unsplit + split - (split >> 1)).to_string(),
                    );
                }
                f.join("\t")
            })
            .collect();
        let _ = fs::write(&path, failed.join("\n"));
    }
    let out = tmp.join("o.tsv");
    let mut args = vec![String::from("-o"), out.display().to_string()];
    args.extend(specs);
    let (ok, err) = run_screen(&args);
    assert!(
        ok && err.contains("'S011', 'S023' share a profile"),
        "{err}"
    );
    let summary = fs::read_to_string(tmp.join("o.tsv.samples.tsv")).unwrap_or_default();
    for (s, line) in summary.lines().skip(1).enumerate() {
        let qc = ["PASS", "STANDS_APART"][usize::from(s == 11 || s == 23)];
        assert_eq!(line, format!("S{s:03}\tNA\t{qc}\t600"));
    }
    let _ = fs::remove_dir_all(&tmp);
}

/// Other sample orders give the same rows per sample, in the order the samples were given in.
#[test]
fn cli_splice_screen_does_not_depend_on_the_sample_order() {
    let tmp = std::env::temp_dir().join(format!("pulsar_splice_order_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp);
    let specs = write_noisy_cohort(&tmp, 30, 60);
    let out = tmp.join("o.tsv").display().to_string();
    for null in ["bb-ae", "loo-bb"] {
        let run = |specs: &[&String]| {
            let o = Command::new(env!("CARGO_BIN_EXE_pulsar"))
                .args(["splice-screen", "--null", null, "--all", "-o", &out])
                .args(specs)
                .output();
            assert!(o.is_ok_and(|o| o.status.success()));
            [&out, &format!("{out}.samples.tsv")]
                .map(|p| fs::read_to_string(p).unwrap_or_default())
                .map(|t| t.lines().skip(1).map(str::to_owned).collect::<Vec<_>>())
        };
        let (sorted, reversed) = (
            run(&specs.iter().collect::<Vec<_>>()),
            run(&specs.iter().rev().collect::<Vec<_>>()),
        );
        for (mut want, got) in sorted.into_iter().zip(reversed) {
            let sample = |l: &String| std::cmp::Reverse(l[..4].to_owned());
            assert!(want.len() >= 30);
            want.sort_by_key(sample);
            assert!(want == got, "{null}");
        }
    }
    let _ = fs::remove_dir_all(&tmp);
}
