//! Unit and CLI tests for `pulsar outrider` (including `--panel`, `--samplesheet`,
//! zero-gene / permuted-gene invariance, proband protection, and mixed-protocol guard).

use std::fs;
use std::path::{Path, PathBuf};

use pulsar_core::quant_outrider::{FdrMethod, OutriderConfig, OutriderNull};
use pulsar_core::splicing::SpliceStrand;

use super::*;

fn args(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_owned()).collect()
}

fn err(v: &[&str]) -> String {
    parse_outrider_args(&args(v))
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default()
}

#[test]
fn outrider_args_set_thresholds_and_sort_samples_by_name() {
    let a = parse_outrider_args(&args(&[
        "b=x/b.tsv",
        "--max-fdr",
        "0.1",
        "--min-abs-log2fc",
        "1.5",
        "--min-median-count",
        "3",
        "--latent-q",
        "4",
        "-o",
        "out.tsv",
        "a=a.tsv",
    ]));
    let Ok(a) = a else {
        panic!("valid args rejected");
    };
    let names: Vec<&str> = a.samples.iter().map(|s| s.0.as_str()).collect();
    assert_eq!((names, a.rank), (vec!["a", "b"], vec![1, 0]));
    assert_eq!(a.n_cases, 2);
    assert_eq!(a.samples[1].1, PathBuf::from("x/b.tsv"));
    assert_eq!(a.out, PathBuf::from("out.tsv"));
    let c = &a.cfg;
    let got = [c.max_fdr, c.min_abs_log2_fc, c.min_median_count];
    let want = [0.1, 1.5, 3.0];
    assert!(
        got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-12),
        "{got:?}"
    );
    assert_eq!(c.latent_q, Some(4));
    assert_eq!(c.null, OutriderNull::NbAe, "nb-ae is the default");
    assert!(err(&["--null", "nb-ml", "-o", "o", "a=a.tsv"]).contains("invalid --null"));
    assert_eq!(c.fdr_method, FdrMethod::By, "BY is the default per P0.5");
    let t = parse_outrider_args(&args(&[
        "--null",
        "t",
        "--fdr-method",
        "bh",
        "-o",
        "o",
        "a=a.tsv",
    ]));
    assert_eq!(
        t.ok().map(|a| (a.cfg.null, a.cfg.fdr_method)),
        Some((OutriderNull::T, FdrMethod::Bh))
    );
}

#[test]
fn outrider_args_reject_missing_output_values_and_bad_numbers() {
    assert!(err(&["a=a.tsv"]).contains("missing -o"));
    assert!(err(&["a=a.tsv", "-o"]).contains("missing path after -o"));
    assert!(err(&["-o", "o.tsv", "--max-fdr", "x"]).contains("invalid --max-fdr"));
    assert!(err(&["-o", "o.tsv", "--latent-q", "-1"]).contains("invalid --latent-q"));
    assert!(err(&["-o", "o.tsv", "--min-median-count"]).contains("missing path after"));
    assert!(err(&["-o", "o.tsv", "--null", "nb"]).contains("invalid --null 'nb'"));
    let q32 = ["--latent-q", "32", "-o", "o", "a=a.tsv", "--null", "t"];
    assert!(err(&q32[..5]).contains("--latent-q must be <= 31 with --null nb-ae"));
    assert!(
        parse_outrider_args(&args(&q32)).is_ok(),
        "the t null ignores q"
    );
    assert!(err(&["-o", "o.tsv", "--fdr-method", "x"]).contains("invalid --fdr-method 'x'"));
    let bad_spec = err(&["-o", "o.tsv", "a.tsv"]);
    assert!(bad_spec.contains("expected <sample>=<genes.tsv>, got 'a.tsv'"));
    assert!(err(&["-o", "o.tsv", "--bogus=1", "a=a.tsv"]).contains("unknown outrider argument"));
    assert!(err(&["-o", "o.tsv", "=a.tsv"]).contains("non-empty"));
    assert!(err(&["-o", "o.tsv", "a="]).contains("non-empty"));
}

#[test]
fn outrider_args_reject_panel_only_and_duplicate_paths() {
    assert!(err(&["-o", "o.tsv", "--panel", "p=p.tsv"]).contains("need >= 1"));
    assert!(
        err(&[
            "-o",
            "o.tsv",
            "proband=same.tsv",
            "--panel",
            "ctrl=same.tsv"
        ])
        .contains("duplicate sample path")
    );
    let twice = args(&["-o", "o.tsv", "a=same.tsv", "b=same.tsv"]);
    let splice = crate::cmd_splice_screen::parse_splice_screen_args(&twice);
    for e in [parse_outrider_args(&twice).err(), splice.err()] {
        assert!(e.is_some_and(|e| e.to_string().contains("duplicate sample path")));
    }
    let dir = std::env::temp_dir().join(format!("pulsar_or_duppath_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let sheet = dir.join("dup.tsv");
    fs::write(&sheet, "sample\tpath\nA\tsame.tsv\nB\tsame.tsv\n").expect("write dup sheet");
    let msg = err(&["-o", "o.tsv", "--samplesheet", &sheet.display().to_string()]);
    let _ = fs::remove_dir_all(&dir);
    assert!(msg.contains("duplicate sample path"), "{msg}");
}

const HEAD: &str = "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\n";

#[test]
fn genes_table_maps_columns_by_name_and_shares_chromosome_ids() {
    let one = "tpm\tgene_id\tase_padj_fdr\tstrand\traw_fragments\tchrom\tgene_name\n\
               2.5\tG1\tNA\t-\t40\tchr2\tA1\n\n";
    let two = format!("{HEAD}G2\tB2\tchr7\t+\t9\t1\t0.01\nG3\tB3\tchr2\t+\t5\t1\t0.5\n");
    let mut chroms = Vec::new();
    let a = parse_genes_tsv(one, &mut chroms).unwrap_or_default();
    let b = parse_genes_tsv(&two, &mut chroms).unwrap_or_default();
    assert_eq!(chroms, ["chr2", "chr7"]);
    assert_eq!((a.len(), b.len()), (1, 2), "blank lines are skipped");
    let g1 = &a[0];
    assert_eq!((g1.gene_id.as_str(), g1.gene_name.as_str()), ("G1", "A1"));
    assert_eq!(
        (g1.chrom_id, g1.strand, g1.raw_fragments),
        (0, SpliceStrand::Reverse, 40)
    );
    assert!((g1.tpm - 2.5).abs() < 1e-12);
    assert!(
        (g1.ase_padj_fdr - 1.0).abs() < 1e-12,
        "NA ASE FDR reads as 1"
    );
    assert_eq!(
        (b[0].chrom_id, b[1].chrom_id, b[0].strand),
        (1, 0, SpliceStrand::Forward)
    );
    assert!((b[0].ase_padj_fdr - 0.01).abs() < 1e-12);
}

#[test]
fn genes_table_rejects_missing_columns_and_non_numeric_tpm() {
    let msg = |t: &str| {
        parse_genes_tsv(t, &mut Vec::new())
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default()
    };
    assert!(msg(&HEAD.replace("\ttpm", "\tTPM")).contains("lacks column 'tpm'"));
    assert!(msg("").contains("lacks column 'gene_id'"));
    assert!(msg(&format!("{HEAD}G1\tA\tchr1\t+\t4\tlots\t1\n")).contains("'lots'"));
    assert!(msg(&format!("{HEAD}G1\tA\tchr1\t+\tabc\t1\t1\n")).contains("'abc'"));
}

#[test]
fn outrider_args_reject_empty_cohort_and_duplicate_names() {
    assert!(err(&["-o", "o.tsv"]).contains("need >= 1"));
    let dup = err(&["-o", "o.tsv", "a=x.tsv", "b=y.tsv", "a=z.tsv"]);
    assert!(dup.contains("duplicate sample name 'a'"), "{dup}");
}

#[test]
fn outrider_args_reject_thresholds_that_would_drop_every_call() {
    for (flag, bad) in [
        ("--max-fdr", ["NaN", "-1", "0", "1.5"]),
        ("--min-abs-log2fc", ["NaN", "-0.5", "inf", "-inf"]),
        ("--min-median-count", ["NaN", "-1", "inf", "-inf"]),
    ] {
        for v in bad {
            let msg = err(&["-o", "o.tsv", flag, v, "a=a.tsv"]);
            assert!(
                msg.contains(&format!("{flag} must be")),
                "{flag} {v}: {msg}"
            );
        }
    }
    for ok in [["--max-fdr", "1"], ["--min-abs-log2fc", "0"]] {
        assert_eq!(err(&["-o", "o.tsv", ok[0], ok[1], "a=a.tsv"]), "");
    }
}

#[test]
fn outrider_refuses_cohorts_without_power() {
    for n in [1, 3, 24] {
        let msg = check_cohort_size(n).err().map(|e| e.to_string());
        assert!(
            msg.is_some_and(|m| m.contains("needs >= 25 samples")),
            "{n}"
        );
    }
    assert!(check_cohort_size(25).is_ok());
}

#[test]
fn outrider_errors_name_the_failing_file() {
    let dir = std::env::temp_dir().join(format!("pulsar_outrider_err_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let bad = dir.join("bad.genes.tsv");
    let _ = fs::write(&bad, format!("{HEAD}G1\tA\tchr1\t+\tabc\t1\t1\n"));
    let missing = dir.join("missing.genes.tsv");
    let run = |p: &Path| {
        let a = OutriderArgs {
            samples: (0..MIN_COHORT)
                .map(|i| (format!("s{i}"), p.to_path_buf()))
                .collect(),
            n_cases: MIN_COHORT,
            rank: (0..MIN_COHORT).collect(),
            out: dir.join("o.tsv"),
            cfg: OutriderConfig::default(),
            all: false,
            min_samples: MIN_COHORT,
            allow_mixed_protocol: false,
        };
        execute_outrider(&a)
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default()
    };
    let (m1, m2) = (run(&missing), run(&bad));
    let _ = fs::remove_dir_all(&dir);
    assert!(m1.contains("missing.genes.tsv"), "{m1}");
    assert!(m2.contains("bad.genes.tsv") && m2.contains("'abc'"), "{m2}");
}

#[test]
fn latent_q_row_records_cli_q_and_skips_the_t_default() {
    let mut cfg = OutriderConfig {
        latent_q: Some(7),
        null: OutriderNull::NbAe,
        ..OutriderConfig::default()
    };
    assert_eq!(resolve_latent_q(&[], &mut cfg).as_deref(), Some("7\tcli\n"));
    let mut t = OutriderConfig {
        null: OutriderNull::T,
        ..OutriderConfig::default()
    };
    assert_eq!(resolve_latent_q(&[], &mut t), None);
    cfg.latent_q = None;
    assert_eq!(resolve_latent_q(&[], &mut cfg), None);
    assert_eq!(cfg.latent_q, None);
}

#[test]
fn outrider_reads_tsv_gz_and_all_emits_full_columns() {
    let dir = std::env::temp_dir().join(format!("pulsar_outrider_gz_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let mut samples = Vec::new();
    for s in 0..25usize {
        let mut body = String::from(HEAD);
        for g in 0..4usize {
            let (cnt, tpm, fdr) = if s == 0 && g == 0 {
                (5, 0.5, "0.001")
            } else {
                (100 + ((s * 7 + g * 13) % 17), 10.0, "NA")
            };
            let _ = writeln!(body, "G{g}\tSYM{g}\tchr1\t+\t{cnt}\t{tpm}\t{fdr}");
        }
        let p = dir.join(format!("S{s}.genes.tsv.gz"));
        let mut enc = flate2::write::GzEncoder::new(
            fs::File::create(&p).expect("create gz"),
            flate2::Compression::fast(),
        );
        enc.write_all(body.as_bytes()).expect("write gz");
        enc.finish().expect("finish gz");
        samples.push(format!("S{s}={}", p.display()));
    }
    let out = dir.join("all.tsv");
    let mut argv = vec![
        String::from("--null"),
        String::from("t"),
        String::from("--all"),
        String::from("-o"),
        out.display().to_string(),
    ];
    argv.extend(samples);
    let parsed = parse_outrider_args(&argv).expect("parse --all");
    assert!(parsed.all);
    execute_outrider(&parsed).expect("execute outrider on .tsv.gz");
    let txt = fs::read_to_string(&out).expect("read out");
    let mut lines = txt.lines();
    assert_eq!(
        lines.next(),
        Some(
            "sample\tgene_id\tgene_name\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\traw_count\texpected_count"
        )
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 25 * 4, "all 100 (sample, gene) cells emitted");
    let s0g0 = rows
        .iter()
        .find(|r| r[0] == "S0" && r[1] == "G0")
        .expect("S0 G0 present");
    assert_eq!(s0g0[2], "SYM0");
    assert_eq!(s0g0[3], "0.5000");
    assert_eq!(s0g0[9], "true");
    assert_eq!(s0g0[10], "5");
    assert!(s0g0[11].parse::<f64>().is_ok_and(|v| v > 50.0));
    let _ = fs::remove_dir_all(&dir);
}

fn write_synth_cohort(
    dir: &Path,
    (n_samples, n_genes): (usize, usize),
    (zero_genes, reverse_genes): (usize, bool),
    proband_outliers: usize,
) -> Vec<(String, PathBuf)> {
    let mut out = Vec::with_capacity(n_samples);
    for s in 0..n_samples {
        let mut rows: Vec<String> = Vec::with_capacity(n_genes + zero_genes);
        for g in 0..n_genes {
            let base = 200 + ((s * 11 + g * 17) % 31);
            let cnt = if s == 0 && g < proband_outliers {
                if g % 2 == 0 { base * 12 } else { 1 }
            } else {
                base
            };
            rows.push(format!("G{g:04}\tSYM{g}\tchr1\t+\t{cnt}\t10.0\tNA\n"));
        }
        for z in 0..zero_genes {
            rows.push(format!("Z{z:04}\tZERO{z}\tchr1\t+\t0\t0.0\tNA\n"));
        }
        if reverse_genes {
            rows.reverse();
        }
        let mut body = String::from(HEAD);
        for r in rows {
            body.push_str(&r);
        }
        let p = dir.join(format!("S{s:03}.tsv"));
        fs::write(&p, body).expect("write synth");
        out.push((format!("S{s:03}"), p));
    }
    out
}

#[test]
fn panel_normal_case_matches_all_case_byte_identically_for_both_nulls() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_panel_eq_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let specs = write_synth_cohort(&dir, (30, 40), (0, false), 1);
    for null in ["nb-ae", "t"] {
        let out_all = dir.join(format!("all_{null}.tsv"));
        let out_panel = dir.join(format!("panel_{null}.tsv"));
        let mut argv_all = args(&[
            "--null",
            null,
            "--latent-q",
            "2",
            "--all",
            "-o",
            &out_all.display().to_string(),
        ]);
        for (n, p) in &specs {
            argv_all.push(format!("{n}={}", p.display()));
        }
        let mut argv_panel = args(&[
            "--null",
            null,
            "--latent-q",
            "2",
            "--all",
            "-o",
            &out_panel.display().to_string(),
            &format!("{}={}", specs[0].0, specs[0].1.display()),
        ]);
        for (n, p) in &specs[1..] {
            argv_panel.push(String::from("--panel"));
            argv_panel.push(format!("{n}={}", p.display()));
        }
        execute_outrider(&parse_outrider_args(&argv_all).expect("all")).expect("run all");
        execute_outrider(&parse_outrider_args(&argv_panel).expect("panel")).expect("run panel");

        let all_txt = fs::read_to_string(&out_all).expect("read all");
        let panel_txt = fs::read_to_string(&out_panel).expect("read panel");
        let all_s0: Vec<&str> = all_txt
            .lines()
            .enumerate()
            .filter(|&(i, l)| i == 0 || l.starts_with("S000\t"))
            .map(|(_, l)| l)
            .collect();
        let panel_lines: Vec<&str> = panel_txt.lines().collect();
        assert_eq!(panel_lines, all_s0, "null={null} panel != all-case S000");
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn dysregulated_proband_in_panel_mode_keeps_calls_with_many_outliers_kept() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_proband_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    // 100 samples x 600 genes, 500 planted outliers in proband S000.
    let specs = write_synth_cohort(&dir, (100, 600), (0, false), 500);
    let out = dir.join("proband.tsv");
    let sheet = dir.join("cohort.tsv");
    let mut sheet_body = String::from("sample\tpath\trole\n");
    for (i, (n, p)) in specs.iter().enumerate() {
        let role = if i == 0 { "case" } else { "panel" };
        let fname = p.file_name().expect("fname").to_string_lossy();
        let _ = writeln!(sheet_body, "{n}\t{fname}\t{role}");
    }
    fs::write(&sheet, sheet_body).expect("write sheet");
    let argv = args(&[
        "--null",
        "t",
        "--latent-q",
        "2",
        "--samplesheet",
        &sheet.display().to_string(),
        "-o",
        &out.display().to_string(),
    ]);
    let parsed = parse_outrider_args(&argv).expect("parse proband");
    assert_eq!((parsed.n_cases, parsed.samples.len()), (1, 100));
    execute_outrider(&parsed).expect("run proband");

    let calls_txt = fs::read_to_string(&out).expect("read calls");
    let call_rows: Vec<&str> = calls_txt.lines().skip(1).collect();
    assert!(
        call_rows.len() >= 400,
        "dysregulated proband must keep its calls, got {}",
        call_rows.len()
    );
    assert!(call_rows.iter().all(|l| l.starts_with("S000\t")));
    let ab_txt = fs::read_to_string(dir.join("proband.tsv.aberrant.tsv")).expect("read aberrant");
    assert!(
        ab_txt.contains("S000\tMANY_OUTLIERS_KEPT\tkept"),
        "expected MANY_OUTLIERS_KEPT in aberrant table:\n{ab_txt}"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn zero_gene_and_permuted_gene_order_give_byte_identical_outrider_output() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_inv_{}", std::process::id()));
    let (d1, d2) = (dir.join("a"), dir.join("b"));
    let _ = fs::create_dir_all(&d1);
    let _ = fs::create_dir_all(&d2);
    let s1 = write_synth_cohort(&d1, (25, 30), (0, false), 1);
    let s2 = write_synth_cohort(&d2, (25, 30), (20, true), 1);
    let (o1, o2) = (dir.join("o1.tsv"), dir.join("o2.tsv"));
    for (specs, out) in [(&s1, &o1), (&s2, &o2)] {
        let mut argv = args(&[
            "--null",
            "nb-ae",
            "--latent-q",
            "2",
            "--all",
            "-o",
            &out.display().to_string(),
        ]);
        for (n, p) in specs {
            argv.push(format!("{n}={}", p.display()));
        }
        execute_outrider(&parse_outrider_args(&argv).expect("parse")).expect("exec");
    }
    assert_eq!(
        fs::read(&o1).expect("read o1"),
        fs::read(&o2).expect("read o2"),
        "zero-gene presence and gene-order permutation must be byte-identical"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn mixed_protocol_exits_before_fitting_unless_allowed() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_proto_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let mut specs = write_synth_cohort(&dir, (25, 10), (0, false), 0);
    let lr_p = dir.join("LR0.tsv");
    let mut lr_body = String::from(
        "gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr\tprotocol\n",
    );
    for g in 0..10usize {
        let _ = writeln!(lr_body, "G{g:04}\tSYM{g}\tchr1\t+\t200\t10.0\tNA\tont-drna");
    }
    fs::write(&lr_p, lr_body).expect("write lr");
    specs.push((String::from("LR0"), lr_p));

    let out = dir.join("mixed.tsv");
    let mut argv = args(&["--null", "t", "-o", &out.display().to_string()]);
    for (n, p) in &specs {
        argv.push(format!("{n}={}", p.display()));
    }
    let err = execute_outrider(&parse_outrider_args(&argv).expect("parse"))
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        err.contains("mixed protocols") && err.contains("ont-drna") && !out.exists(),
        "expected pre-fit abort: {err}"
    );

    argv.insert(0, String::from("--allow-mixed-protocol"));
    execute_outrider(&parse_outrider_args(&argv).expect("parse allow")).expect("allow mixed");
    assert!(out.exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn panel_1t_equals_16t_byte_identically() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_1t16t_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let specs = write_synth_cohort(&dir, (30, 40), (0, false), 1);
    let run_with_threads = |threads: usize, out: &Path| {
        let mut argv = args(&[
            "--null",
            "nb-ae",
            "--latent-q",
            "2",
            "--all",
            "-o",
            &out.display().to_string(),
            &format!("{}={}", specs[0].0, specs[0].1.display()),
        ]);
        for (n, p) in &specs[1..] {
            argv.push(String::from("--panel"));
            argv.push(format!("{n}={}", p.display()));
        }
        let parsed = parse_outrider_args(&argv).expect("parse");
        let pool = pulsar_core::index::rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        pool.install(|| execute_outrider(&parsed)).expect("exec");
        fs::read(out).expect("read")
    };
    let b1 = run_with_threads(1, &dir.join("t1.tsv"));
    let b16 = run_with_threads(16, &dir.join("t16.tsv"));
    assert_eq!(b1, b16, "panel mode 1T != 16T");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn splice_screen_samplesheet_and_mixed_protocol_guard() {
    use crate::cmd_splice_screen::{execute_splice_screen, parse_splice_screen_args};
    let dir = std::env::temp_dir().join(format!("pulsar_ss_proto_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let sr_hdr = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard\tn_split_ambiguous\n";
    let lr_hdr = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard\tn_split_ambiguous\tprotocol\n";
    let sheet = dir.join("ss.tsv");
    let mut sheet_body = String::from("sample\tpath\trole\n");
    for i in 0..5usize {
        let p = dir.join(format!("s{i}.tsv"));
        fs::write(
            &p,
            format!("{sr_hdr}chr1\t100\t200\t+\t30\t2\t2\t0.88\t0\n"),
        )
        .expect("sr");
        let role = if i == 0 { "case" } else { "panel" };
        let _ = writeln!(sheet_body, "S{i}\ts{i}.tsv\t{role}");
    }
    fs::write(&sheet, sheet_body).expect("sheet");
    let lr = dir.join("lr.tsv");
    fs::write(
        &lr,
        format!("{lr_hdr}chr1\t100\t200\t+\t30\t2\t2\t0.88\t0\tont-drna\n"),
    )
    .expect("lr");
    let out = dir.join("out.tsv");
    let mut argv = args(&[
        "--null",
        "loo-bb",
        "--min-samples",
        "5",
        "--min-coverage",
        "5",
        "--samplesheet",
        &sheet.display().to_string(),
        "--panel",
        &format!("LR0={}", lr.display()),
        "-o",
        &out.display().to_string(),
    ]);
    let err = execute_splice_screen(&parse_splice_screen_args(&argv).expect("parse"))
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        err.contains("mixed protocols") && err.contains("ont-drna") && !out.exists(),
        "expected pre-fit abort: {err}"
    );
    argv.insert(0, String::from("--allow-mixed-protocol"));
    execute_splice_screen(&parse_splice_screen_args(&argv).expect("parse allow")).expect("allow");
    assert!(out.exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn nbae_dysregulated_proband_with_strong_batch_factor_bounds_fps_on_unplanted_genes() {
    let dir = std::env::temp_dir().join(format!("pulsar_or_nbae_batch_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let (n_samples, n_genes, n_planted) = (50usize, 1_000usize, 300usize);
    let out = dir.join("proband_nbae.tsv");
    let mut argv = args(&[
        "--null",
        "nb-ae",
        "--latent-q",
        "1",
        "-o",
        &out.display().to_string(),
    ]);
    for s in 0..n_samples {
        let batch = if s % 2 == 0 { 1.0_f64 } else { -1.0_f64 };
        let mut body = String::from(HEAD);
        for g in 0..n_genes {
            let load = if g % 2 == 0 { 0.8_f64 } else { -0.8_f64 };
            let jitter = f64::from(u32::try_from((s * 13 + g * 7) % 11).unwrap_or(0));
            let base =
                (400.0 * pulsar_core::fmath::exp(batch * load) * (0.95 + jitter * 0.01)).round();
            let cnt = if s == 0 && g < n_planted {
                if g % 2 == 0 {
                    base * 12.0
                } else {
                    (base / 15.0).max(1.0)
                }
            } else {
                base
            };
            let _ = writeln!(body, "G{g:04}\tSYM{g}\tchr1\t+\t{cnt:.0}\t10.0\tNA");
        }
        let p = dir.join(format!("S{s:03}.tsv"));
        fs::write(&p, body).expect("write batch sample");
        if s > 0 {
            argv.push(String::from("--panel"));
        }
        argv.push(format!("S{s:03}={}", p.display()));
    }
    execute_outrider(&parse_outrider_args(&argv).expect("parse nbae batch")).expect("run nbae");
    let ab = fs::read_to_string(dir.join("proband_nbae.tsv.aberrant.tsv")).expect("read ab");
    assert!(ab.contains("S000\tMANY_OUTLIERS_KEPT\tkept"), "{ab}");
    let txt = fs::read_to_string(&out).expect("read calls");
    let (mut tp, mut fp) = (0usize, 0usize);
    for line in txt.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols[0], "S000");
        if cols[1][1..].parse::<usize>().expect("gid") < n_planted {
            tp += 1;
        } else {
            fp += 1;
        }
    }
    assert!(
        tp >= 270 && fp <= 10,
        "nb-ae batch proband: tp={tp}/300 fp={fp}/700"
    );
    let _ = fs::remove_dir_all(&dir);
}
