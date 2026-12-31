//! Unit and in-process CLI tests for `pulsar splice-screen` (including `--gtf` gene aggregation).

use std::{fs, io};

use pulsar_core::quant_outrider::FdrMethod;
use pulsar_core::splicing::{PackedJunctionKey, SpliceStrand, drop_unsplit_junctions};

use super::input::parse_fraser_tsv;
use super::write::with_output;
use super::*;

#[test]
fn splice_screen_drops_junctions_without_split_reads_in_any_sample() {
    let tsv = |a: u32, b: u32| {
        format!(
            "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
             chr1\t100\t200\t+\t0\t30\t0.003\nchr1\t300\t400\t+\t{a}\t30\t{b}\n"
        )
    };
    let mut chroms = Vec::new();
    let mut cohort = vec![
        parse_fraser_tsv(&tsv(0, 0), &mut chroms).unwrap_or_default(),
        parse_fraser_tsv(&tsv(5, 0), &mut chroms).unwrap_or_default(),
    ];
    drop_unsplit_junctions(&mut cohort);
    let donors: Vec<Vec<u32>> = cohort
        .iter()
        .map(|rows| rows.iter().map(|r| r.key.donor_pos()).collect())
        .collect();
    assert_eq!(donors, [[300], [300]]);
}

#[test]
fn splice_screen_mode_follows_cohort_size_gates() {
    let err = screen_mode(24).map_err(|e| e.to_string());
    assert!(err.is_err_and(|e| e.contains("--panel")));
    for n in [25, 40, 99] {
        assert_eq!(screen_mode(n).ok(), Some(Mode::Rank), "N = {n}");
    }
    assert_eq!(screen_mode(100).ok(), Some(Mode::Calls));
}

#[test]
fn splice_screen_flags_samples_with_more_than_50_calls() {
    let names = [String::from("a"), String::from("b")];
    let got = sample_summary(&names, Some(&[50, 51]), &[900, 1_000], &[], &[0, 1]);
    assert_eq!(
        got,
        "sample\tcalls\tqc\ttested\na\t50\tPASS\t900\nb\t51\tFAIL\t1000\n"
    );
}

#[test]
fn splice_screen_flags_samples_without_enough_tested_cells() {
    let names = ["empty", "half", "ok"].map(String::from);
    let got = sample_summary(
        &names,
        Some(&[0, 1, 2]),
        &[0, 499, 500, 1_000, 1_000, 1_000, 1_000],
        &[],
        &[0, 1, 2],
    );
    assert_eq!(
        got,
        "sample\tcalls\tqc\ttested\nempty\t0\tNO_DATA\t0\nhalf\t1\tLOW_DATA\t499\n\
         ok\t2\tPASS\t500\n"
    );
}

#[test]
fn loo_bb_tested_counts_match_the_tested_cells() {
    let (mut cohort, _) = synthetic_cohort();
    cohort[3].clear();
    let cfg = screen_cfg(Mode::Rank, true);
    let screen = CohortScreen::new(&cohort, &cfg);
    let (total, cells) = screen.cells(|_| true, 1.0, |c| c.sample_idx);
    let per = screen.tested_per_sample();
    assert_eq!(per.iter().map(|t| t.0).sum::<usize>(), total);
    for (s, &(n, comparable)) in per.iter().enumerate() {
        assert_eq!(n, cells.iter().filter(|&&c| c == s).count(), "sample {s}");
        assert_eq!(comparable, n > 0, "sample {s}");
    }
}

#[test]
fn splice_screen_site_sums_add_junctions_sharing_a_site_across_strands() {
    let tsv = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
               chr1\t100\t200\t+\t3\t0\t0.5\nchr1\t100\t300\t.\t4\t0\t0.5\n";
    let rows = parse_fraser_tsv(tsv, &mut Vec::new()).unwrap_or_default();
    let sums: Vec<_> = rows
        .iter()
        .map(|r| (r.donor_split_sum, r.acceptor_split_sum))
        .collect();
    assert_eq!(sums, [(7, 3), (7, 4)]);
}

#[test]
fn splice_screen_rejects_unknown_flags_and_empty_sample_specs() {
    let bad = |v: &[&str]| {
        let a: Vec<String> = v.iter().map(|s| (*s).to_owned()).collect();
        parse_splice_screen_args(&a).is_err()
    };
    for case in [
        &["-o", "o.tsv", "--bogus=1", "a=x.tsv"][..],
        &["-o", "o.tsv", "=x.tsv"],
        &["-o", "o.tsv", "a="],
        &["-o", "o.tsv", "a=x.tsv", "--panel", "=y.tsv"],
    ] {
        assert!(bad(case), "{case:?}");
    }
}

#[test]
fn splice_screen_rejects_duplicate_names_empty_cohort_and_zero_top_k() {
    let args = |v: &[&str]| -> Vec<String> { v.iter().map(|s| (*s).to_owned()).collect() };
    let bad = |v: &[&str]| parse_splice_screen_args(&args(v)).is_err();
    assert!(bad(&["-o", "o.tsv", "a=x.tsv", "a=y.tsv"]));
    assert!(bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "a=y.tsv"]));
    assert!(bad(&["-o", "o.tsv", "--panel", "a=y.tsv"]));
    assert!(bad(&["-o", "o.tsv", "--top-k", "0", "a=x.tsv"]));
    assert!(!bad(&["-o", "o.tsv", "a=x.tsv", "--panel", "b=y.tsv"]));
    assert!(bad(&[
        "-o",
        "o.tsv",
        "--null",
        "loo-bb",
        "--latent-q",
        "3",
        "a=x.tsv"
    ]));
    let default = parse_splice_screen_args(&args(&["-o", "o", "--latent-q", "3", "a=x"]));
    assert_eq!(
        default
            .ok()
            .and_then(|c| c.args.bb_ae)
            .and_then(|c| c.latent_q),
        Some(3),
        "bb-ae is the default null"
    );
    let loo = parse_splice_screen_args(&args(&["-o", "o", "--null", "loo-bb", "a=x"]));
    assert!(loo.is_ok_and(|c| c.args.bb_ae.is_none()));
    assert!(bad(&["-o", "o.tsv", "--null", "bb", "a=x.tsv"]));
    assert!(bad(&[
        "-o",
        "o.tsv",
        "--null",
        "bb-ae",
        "--latent-q",
        "0",
        "a=x.tsv"
    ]));
    assert!(bad(&[
        "-o",
        "o.tsv",
        "--null",
        "bb-ae",
        "--fdr-method",
        "x",
        "a=x.tsv"
    ]));
    let ok = parse_splice_screen_args(&args(&[
        "-o",
        "o",
        "--null",
        "bb-ae",
        "--fdr-method",
        "bh",
        "a=x",
    ]));
    let ae = ok.ok().and_then(|c| c.args.bb_ae);
    assert_eq!(
        ae.map(|c| (c.latent_q, c.fdr_method)),
        Some((None, FdrMethod::Bh))
    );
}

#[test]
fn splice_screen_gtf_guards_cohort_paths_against_genes_tsv_collisions() {
    let args = |v: &[&str]| -> Vec<String> { v.iter().map(|s| (*s).to_owned()).collect() };
    let bad = |v: &[&str]| parse_splice_screen_args(&args(v)).is_err();
    assert!(bad(&["-o", "o.tsv", "--gtf", "o.tsv", "a=x.tsv"]));
    assert!(bad(&["-o", "o.tsv", "--gtf", "o.tsv.genes.tsv", "a=x.tsv"]));
    assert!(bad(&["-o", "o.tsv", "--gtf", "g.gtf", "a=o.tsv.genes.tsv"]));
    assert!(!bad(&["-o", "o.tsv", "a=o.tsv.genes.tsv"]));
    let ok = parse_splice_screen_args(&args(&["-o", "o.tsv", "--gtf", "g.gtf", "a=x.tsv"]));
    assert_eq!(ok.ok().and_then(|c| c.gtf), Some(PathBuf::from("g.gtf")));
}

fn synthetic_cohort() -> (Vec<Vec<Fraser2JaccardRow>>, Vec<String>) {
    let (mut chroms, mut cohort, mut x) = (Vec::new(), Vec::new(), 0x5eed_u64);
    let mut next = |m: u32| {
        x = x
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from((x >> 33) % u64::from(m)).unwrap_or(0)
    };
    for s in 0..30u32 {
        let mut tsv =
            String::from("chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n");
        for j in 0..40u32 {
            let base = if s < 2 && j % 9 == 0 { 0 } else { 30 };
            let split = if next(5) == 0 { 0 } else { base + next(60) };
            let u = next(25);
            let (chrom, don) = (1 + u32::from(j % 5 == 0), 1_000 + (j >> 1) * 1_000);
            let acc = don + 300 + (j % 2) * 200;
            let jac = f64::from(split) / f64::from((split + u).max(1));
            let _ = writeln!(tsv, "chr{chrom}\t{don}\t{acc}\t+\t{split}\t{u}\t{jac:.6}");
        }
        cohort.push(parse_fraser_tsv(&tsv, &mut chroms).unwrap_or_default());
    }
    drop_unsplit_junctions(&mut cohort);
    (cohort, chroms)
}

#[test]
fn splice_screen_streamed_all_equals_materialised_all_bytes() {
    let (cohort, chroms) = synthetic_cohort();
    let samples: Vec<(String, PathBuf)> =
        (0..20).map(|s| (format!("S{s}"), PathBuf::new())).collect();
    let fmt = RowFmt {
        samples: &samples,
        rank: &(0..20).collect::<Vec<_>>(),
        chroms: &chroms,
        padj: true,
    };
    let cfg = screen_cfg(Mode::Rank, true);
    let mut want = Vec::new();
    for c in &screen(&cohort, &cfg, 20, Mode::Rank, None) {
        assert!(fmt.row(&mut want, c, 0).is_ok());
    }
    assert!(want.split(|&b| b == b'\n').count() > 20 * 30);
    for batch in [1, 7, 64] {
        let mut got = Vec::new();
        let mut out = ScreenOut {
            fmt: &fmt,
            w: &mut got,
            gene: None,
        };
        assert!(write_all(&cohort, &cfg, &mut out, batch).is_ok());
        assert!(got == want, "batch {batch}");
    }
}

#[test]
fn splice_screen_gz_output_round_trips() {
    let dir = std::env::temp_dir().join(format!("pulsar_ss_gz_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let path = dir.join("o.tsv.gz");
    assert!(with_output(&path, |w| w.write_all(b"a\tb\n")).is_ok());
    let mut text = String::new();
    let read = fs::File::open(&path)
        .and_then(|f| io::Read::read_to_string(&mut flate2::read::GzDecoder::new(f), &mut text));
    assert!(read.is_ok() && text == "a\tb\n", "{text}");
    let failed = dir.join("failed.tsv");
    assert!(with_output(&failed, |_| Err::<(), _>(io::Error::other("boom"))).is_err());
    let partial = dir.join("failed.tsv.partial");
    assert!(
        !failed.exists() && !partial.exists(),
        "a failed write leaves no output"
    );
    assert!(!dir.join("o.tsv.gz.partial").exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn ambiguous_reads_are_passed_on_to_the_table() {
    let old = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
               chr1\t100\t250\t+\t20\t15\t0.571429\n";
    let new = old
        .replace("jaccard\n", "jaccard\tn_split_ambiguous\n")
        .replace("571429\n", "571429\t7\n");
    let samples = [("S1".to_owned(), PathBuf::new())];
    for (text, want) in [(new.as_str(), "7"), (old, "NA")] {
        let mut chroms = Vec::new();
        let row = parse_fraser_tsv(text, &mut chroms).expect("parse")[0];
        let fmt = RowFmt {
            samples: &samples,
            rank: &[0],
            chroms: &chroms,
            padj: false,
        };
        let cell = Fraser2CohortOutlier {
            sample_idx: 0,
            row,
            total_denom: 35,
            cohort_mean_jaccard: 0.5,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        };
        let mut out = Vec::new();
        fmt.header(&mut out).expect("header");
        fmt.row(&mut out, &cell, 1).expect("row");
        let table = String::from_utf8(out).expect("utf8");
        let last: Vec<_> = table.lines().map(|l| l.rsplit('\t').next()).collect();
        assert_eq!(last, [Some("n_split_ambiguous"), Some(want)]);
    }
}

#[test]
fn fraser_tsv_round_trips_u_donor_u_acceptor_falls_back_and_reads_gz() {
    let key = PackedJunctionKey::new(0, 100, 250, SpliceStrand::Forward).expect("key");
    let outlier = Fraser2CohortOutlier {
        sample_idx: 0,
        row: Fraser2JaccardRow {
            key,
            split_count: 20,
            ambiguous_split: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: 20,
            acceptor_split_sum: 20,
            unsplit_donor: 6,
            unsplit_acceptor: 9,
            jaccard: 20.0 / 35.0,
        },
        total_denom: 35,
        cohort_mean_jaccard: 0.5,
        delta_jaccard: 0.0,
        z_score: 0.0,
        p_value: 1.0,
        padj_fdr: 1.0,
    };
    let contig = pulsar_io::fasta::FastaContig {
        name: "chr1".into(),
        seq: b"ACGT".to_vec(),
    };
    let recs = pulsar_io::ga4gh::build_fraser2_records("S1", &[contig], &[outlier], &[]);
    let tsv = pulsar_io::ga4gh::format_fraser2_tsv(&recs);

    let mut chroms = Vec::new();
    let parsed = parse_fraser_tsv(&tsv, &mut chroms).expect("round-trip parse");
    assert_eq!(
        (parsed[0].unsplit_donor, parsed[0].unsplit_acceptor),
        (6, 9)
    );

    let legacy = "chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tjaccard\n\
                  chr1\t100\t250\t+\t20\t15\t0.571429\n";
    let leg = parse_fraser_tsv(legacy, &mut Vec::new()).expect("legacy parse");
    assert_eq!((leg[0].unsplit_donor, leg[0].unsplit_acceptor), (15, 0));

    let dir = std::env::temp_dir().join(format!("pulsar_ss_gz_in_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let gz_p = dir.join("s1.fraser.tsv.gz");
    assert!(with_output(&gz_p, |w| w.write_all(tsv.as_bytes())).is_ok());
    let args = SpliceScreenArgs {
        samples: vec![("S1".into(), gz_p)],
        rank: vec![0],
        panel: Vec::new(),
        out: dir.join("out.tsv"),
        top_k: 10,
        all: false,
        bb_ae: None,
    };
    let (cohort, _) = load_cohort(&args).expect("load gzipped fraser tsv");
    assert_eq!(
        (cohort[0][0].unsplit_donor, cohort[0][0].unsplit_acceptor),
        (6, 9)
    );
    let _ = fs::remove_dir_all(&dir);
}
