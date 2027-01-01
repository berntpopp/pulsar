use super::*;
use crate::cmd_bench::parse_bench_args;

#[test]
fn env_switch_accepts_only_0_and_1() {
    let mut v = true;
    assert!(apply_env_switch("K", None, &mut v).is_ok() && v);
    assert!(apply_env_switch("K", Some("0"), &mut v).is_ok() && !v);
    assert!(apply_env_switch("K", Some("1"), &mut v).is_ok() && v);
    for bad in ["false", "off", " 0", ""] {
        let e = apply_env_switch("K", Some(bad), &mut v)
            .err()
            .unwrap_or_default();
        assert!(e.contains("K must be 0 or 1"), "{bad:?}: {e}");
        assert!(v, "a rejected value must not change the switch");
    }
}

#[test]
fn library_strand_flag_defaults_to_none_and_rejects_unknown_values() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let base = "--fasta r.fa --gtf g.gtf --single 1.fq --out-counts c.tsv";
    let strand = |extra: &str| {
        parse_align_args(&ws(&format!("{base} {extra}"))).map(|o| o.config.align.library_strand)
    };
    assert_eq!(strand(""), Ok(LibraryStrand::Unstranded));
    assert_eq!(
        strand("--library-strand reverse"),
        Ok(LibraryStrand::Reverse)
    );
    assert!(strand("--library-strand 2").is_err());
    let counts = |extra: &str| {
        parse_align_args(&ws(&format!("{base} {extra}"))).map(|o| {
            let a = o.config.align;
            (a.count_drop_ambiguous, a.count_unique_only)
        })
    };
    assert_eq!(counts(""), Ok((false, false)));
    let both = "--count-ambiguous drop --count-multimappers unique";
    assert_eq!(counts(both), Ok((true, true)));
    let defaults = "--count-ambiguous assign --count-multimappers all";
    assert_eq!(counts(defaults), Ok((false, false)));
    assert!(counts("--count-ambiguous unique").is_err());
    assert!(counts("--count-multimappers drop").is_err());
}

#[test]
fn ase_flags_default_off_and_parse() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let base = "--fasta r.fa --gtf g.gtf --single 1.fq --out-counts c.tsv";
    let ase = |extra: &str| {
        parse_align_args(&ws(&format!("{base} {extra}"))).map(|o| {
            (
                o.config.align.ase_overlap_all,
                o.config.align.ase_from_calls,
            )
        })
    };
    assert_eq!(ase(""), Ok((false, false)));
    assert_eq!(ase("--ase-overlap all --ase-from-calls"), Ok((true, true)));
    assert_eq!(ase("--ase-overlap best"), Ok((false, false)));
    assert!(ase("--ase-overlap any").is_err());
}

#[test]
fn align_arg_validation_rejects_mismatched_mode_output_flags() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    for bad_align in [
        "--fasta r.fa --pair 1.fq 2.fq --out-phased-vcf p.vcf",
        "--fasta r.fa --single 1.fq --out-phased-vcf p.vcf",
        "--fasta r.fa --pair 1.fq 2.fq --out-asj a.tsv",
        "--fasta r.fa --long l.fq --fusion-min-reads 2",
        "--fasta r.fa --long l.fq --out-fusions f.tsv --fusion-min-reads 0",
        "--fasta r.fa --long l.fq --out-fraser f.tsv",
        "--fasta r.fa --long l.fq --out-counts c.tsv",
        "--fasta r.fa --long l.fq --out-sj sj.tab",
        "--fasta r.fa --long l.fq --out-bedgraph b.bg",
        "--fasta r.fa --long l.fq --out-exon-counts e.tsv",
        "--fasta r.fa --single 1.fq --long l.fq -o a.sam",
        "--fasta r.fa --pair 1.fq 2.fq --out-counts c.tsv",
        "--fasta r.fa --single 1.fq --out-exon-counts e.tsv",
        "--fasta r.fa --pair 1.fq 2.fq -o a.sam --out-sam b.sam",
        "--fasta r.fa --pair 1.fq 2.fq --out-bam a.bam -o b.bam",
        "--fasta r.fa --pair 1.fq 2.fq --rg @RG\\tID:rg1\\nSM:s1",
    ] {
        assert!(parse_align_args(&ws(bad_align)).is_err());
    }
    let t0_opts =
        parse_align_args(&ws("--fasta r.fa --pair 1.fq 2.fq -t 0 --low-mem")).expect("t0 low-mem");
    assert!(t0_opts.config.threads > 0 && t0_opts.low_mem);
    let idx_opts =
        parse_index_args(&ws("--fasta r.fa -t 4 --low-mem -o o.pidx")).expect("idx -t 4");
    assert_eq!((idx_opts.threads, idx_opts.low_mem), (4, true));
    let bench = parse_bench_args(&ws("--fasta r.fa --low-mem")).expect("bench --low-mem");
    assert!(bench.run.low_mem);
    for flag in [
        "--out-sam",
        "--out-bam",
        "--out-cram",
        "--out-fraser",
        "--out-counts",
        "--out-bedgraph",
        "--out-exon-counts",
        "--out-sj",
        "--save-index",
        "--vcf",
    ] {
        assert!(parse_bench_args(&ws(&format!("--fasta r.fa --long l.fq {flag} x"))).is_err());
    }
    for bad_bench in [
        "--fasta r.fa --pair 1.fq 2.fq --long l.fq",
        "--fasta r.fa --single 1.fq --long l.fq",
        "--fasta r.fa --pair 1.fq 2.fq --out-phased-vcf p.vcf",
        "--fasta r.fa --pair 1.fq 2.fq --out-asj a.tsv",
    ] {
        assert!(parse_bench_args(&ws(bad_bench)).is_err());
    }
}

/// IO-P2: `/dev/shm` holds ordinary files, which get sidecars; streams get none.
#[test]
fn sidecars_belong_to_the_first_output_that_is_a_file() {
    let main = |outs: &str| {
        let args = format!("--fasta r.fa --single 1.fq {outs}");
        let ws: Vec<String> = args.split_whitespace().map(str::to_owned).collect();
        let opts = parse_align_args(&ws).ok()?;
        opts.sidecar_output().map(Path::to_path_buf)
    };
    let shm = Path::new("/dev/shm/pulsar-no-such-dir/o.sam");
    assert_eq!(
        main("-o /dev/shm/pulsar-no-such-dir/o.sam").as_deref(),
        Some(shm)
    );
    assert_eq!(sidecars(shm).len(), 2);
    let q = main("-o /proc/self/fd/1 --out-qc q.json");
    assert_eq!(q.as_deref(), Some(Path::new("q.json")));
    assert_eq!(main("-o /dev/stdout"), None);
    assert_eq!(sidecars(Path::new("/proc/self/fd/1")).len(), 0);
}

#[test]
fn write_bai_and_long_out_bam_flags_validate_cleanly() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    for bad in [
        "--fasta r.fa --single 1.fq --write-bai",
        "--fasta r.fa --single 1.fq -o out.sam --write-bai",
        "--fasta r.fa --long l.fq -o out.sam --write-bai",
        "--fasta r.fa --single 1.fq --out-bam /dev/stdout --write-bai",
        "--fasta r.fa --single 1.fq --out-bam 1.fq --write-bai",
    ] {
        assert!(parse_align_args(&ws(bad)).is_err(), "{bad}");
    }
    for ok in [
        "--fasta r.fa --single 1.fq -o out.bam --write-bai",
        "--fasta r.fa --pair 1.fq 2.fq --out-bam out.bam --write-bai",
        "--fasta r.fa --long l.fq -o out.bam",
        "--fasta r.fa --long l.fq --out-bam out.bam --write-bai",
        "--fasta r.fa --long l.fq -o out.bam --write-bai",
    ] {
        let opts = parse_align_args(&ws(ok)).expect(ok);
        assert!(opts.out_bam.is_some(), "{ok}");
        assert_eq!(opts.write_bai, ok.contains("--write-bai"), "{ok}");
    }
}

#[test]
fn align_layered_config_precedence_and_everyday_calling_flags() {
    let dir = std::env::temp_dir().join(format!("pulsar_align_cfg_{}", std::process::id()));
    fs::create_dir_all(&dir).expect("mkdir");
    let cfg_p = dir.join("custom.toml");
    let toml = "[short_vcf]\nmin_depth = 9\nmin_gq = 22\n[phasing]\nmin_depth = 9\nmin_gq = 22\n\
                [fusion]\nmin_reads = 4\nmax_stray_anchor = 14\nmerge_shadows = false\n";
    fs::write(&cfg_p, toml).expect("write toml");
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();

    let def = parse_align_args(&ws("--fasta r.fa --single 1.fq -t 1")).expect("def");
    assert_eq!(
        def.config.to_toml_string(),
        PulsarConfig::default().to_toml_string()
    );
    assert!(!def.phasing_customized);

    let raw = format!(
        "--call-preset strict --preset hifi --config {} --set short_vcf.min_gq=25 \
         --set phasing.min_gq=25 --set fusion.min_reads=5 --min-dp 11 --min-alt 3 \
         --min-af 0.18 --allow-homopolymer-indels true --out-fusions f.tsv \
         --fusion-min-reads 6 --fasta r.fa --long l.fq -t 2",
        cfg_p.display()
    );
    let opts = parse_align_args(&ws(&raw)).expect("layered align");
    let (sv, ph, fu) = (
        opts.config.short_vcf,
        opts.config.phasing,
        opts.config.fusion,
    );
    assert_eq!(opts.config.preset, "hifi");
    assert_eq!(opts.config.call_preset, CallPreset::Strict);
    assert!(opts.phasing_customized);
    assert_eq!((sv.min_depth, sv.min_alt_count, sv.min_gq), (11, 3, 25));
    assert!(!sv.hp_indel_filter && ph.allow_homopolymer_indels == Some(true));
    assert_eq!((ph.min_depth, ph.min_alt_count, ph.min_gq), (11, 3, 25));
    assert_eq!(sv.min_af.to_bits(), 0.18_f64.to_bits());
    assert_eq!(ph.min_af.to_bits(), 0.18_f64.to_bits());
    assert_eq!(
        (fu.min_reads, fu.max_stray_anchor, fu.merge_shadows),
        (6, 14, false)
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn align_calling_flags_toggle_hp_and_reject_bad_values() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let raw = "--fasta r.fa --single 1.fq --min-gq 33 --allow-homopolymer-indels false";
    let o = parse_align_args(&ws(raw)).expect("calling flags");
    assert_eq!(
        (o.config.short_vcf.min_gq, o.config.phasing.min_gq),
        (33, 33)
    );
    assert!(o.config.short_vcf.hp_indel_filter);
    assert_eq!(o.config.phasing.allow_homopolymer_indels, Some(false));
    for bad in [
        "--fasta r.fa --single 1.fq --call-preset bogus",
        "--fasta r.fa --single 1.fq --set short_vcf.nope=1",
        "--fasta r.fa --single 1.fq --set missing_eq",
        "--fasta r.fa --single 1.fq --min-dp 0",
        "--fasta r.fa --single 1.fq --min-alt 0",
        "--fasta r.fa --single 1.fq --min-af 1.5",
        "--fasta r.fa --single 1.fq --min-gq 999",
        "--fasta r.fa --single 1.fq --allow-homopolymer-indels yes",
    ] {
        assert!(parse_align_args(&ws(bad)).is_err(), "{bad}");
    }
}

#[test]
fn tmp_dir_is_explicit_only_and_rejects_missing_file_and_readonly_dirs() {
    use std::os::unix::fs::PermissionsExt as _;

    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let def = parse_align_args(&ws("--fasta r.fa --single 1.fq -t 1")).expect("default");
    assert_eq!(def.config.tmp_dir, None);
    assert_eq!(def.run_spec().tmp_dir, None);

    let root = std::env::temp_dir().join(format!("pulsar_tmpdir_val_{}", std::process::id()));
    let good = root.join("writable");
    let ro = root.join("readonly");
    let file_p = root.join("not_a_dir");
    let missing = root.join("does_not_exist");
    fs::create_dir_all(&good).expect("mkdir good");
    fs::create_dir_all(&ro).expect("mkdir ro");
    fs::write(&file_p, b"x").expect("write file");
    fs::set_permissions(&ro, fs::Permissions::from_mode(0o555)).expect("chmod ro");

    let ok_args = format!(
        "--fasta r.fa --single 1.fq -t 1 --tmp-dir {}",
        good.display()
    );
    let ok = parse_align_args(&ws(&ok_args)).expect("valid --tmp-dir");
    assert_eq!(ok.config.tmp_dir.as_deref(), Some(good.as_path()));
    assert_eq!(ok.run_spec().tmp_dir.as_deref(), Some(good.as_path()));
    assert_eq!(
        ok.config.to_toml_string(),
        PulsarConfig::default().to_toml_string()
    );
    assert!(
        fs::read_dir(&good).expect("read_dir").next().is_none(),
        "probe file must be removed"
    );

    let dup = format!("{ok_args} --tmp-dir {}", good.display());
    assert!(parse_align_args(&ws(&dup)).is_err(), "duplicate --tmp-dir");
    for bad in [&missing, &file_p, &ro] {
        let raw = format!("--fasta r.fa --single 1.fq --tmp-dir {}", bad.display());
        let err = parse_align_args(&ws(&raw)).expect_err(&format!("must reject {}", bad.display()));
        assert!(err.contains("--tmp-dir"), "{err}");
    }
    fs::set_permissions(&ro, fs::Permissions::from_mode(0o755)).expect("restore ro");
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn out_sj_is_short_read_only_and_checked_for_collisions() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let ok = parse_align_args(&ws("--fasta r.fa --single 1.fq --out-sj sj.tab")).expect("sr sj");
    assert_eq!(ok.out_sj.as_deref(), Some(Path::new("sj.tab")));
    assert_eq!(ok.run_spec().out_sj.as_deref(), Some(Path::new("sj.tab")));

    for bad in [
        "--fasta r.fa --long l.fq --out-sj sj.tab",
        "--fasta r.fa --long l.fq --preset hifi --out-sj sj.tab",
        "--fasta r.fa --single 1.fq --out-sj a.tab --out-sj b.tab",
        "--fasta r.fa --single 1.fq --out-sj 1.fq",
        "--fasta r.fa --single 1.fq --out-sj x.tsv --out-fraser x.tsv",
        "--fasta r.fa --single 1.fq -o x.sam --out-sj x.sam.prov.json",
    ] {
        assert!(parse_align_args(&ws(bad)).is_err(), "{bad}");
    }
}

#[test]
fn star_options_are_short_read_only_and_checked() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let sr = "--fasta r.fa --single 1.fq";
    let ok = parse_align_args(&ws(&format!("{sr} --mapq-unique 255 -o x.bam"))).expect("bam");
    assert_eq!(ok.run_spec().mapq_unique, Some(255));
    let stdout = parse_align_args(&ws(&format!("{sr} --mapq-unique 4"))).expect("stdout");
    assert_eq!(stdout.mapq_unique, Some(4));
    for (bad, why) in [
        ("--mapq-unique 3", "from 4 to 255"),
        ("--mapq-unique 256", "from 4 to 255"),
        ("--mapq-unique 255 -o x.pcrm", "SAM or BAM"),
        ("--out-star-counts x.tab", "requires --gtf"),
        ("--out-star-log x --out-star-counts x --gtf g", "--out-star"),
    ] {
        let err = parse_align_args(&ws(&format!("{sr} {bad}"))).expect_err(bad);
        assert!(err.contains(why), "{bad}: {err}");
    }
    for short in [
        "--mapq-unique 255",
        "--out-star-log l",
        "--out-star-counts c",
    ] {
        let long = format!("--fasta r.fa --gtf g --long l.fq {short}");
        let err = parse_align_args(&ws(&long)).expect_err(short);
        assert!(err.contains("short reads"), "{err}");
    }
}

#[test]
fn include_zero_genes_defaults_false_and_preserves_default_toml() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    let def = parse_align_args(&ws("--fasta r.fa --single 1.fq -t 1")).expect("def");
    assert!(!def.config.include_zero_genes);
    assert!(!def.run_spec().include_zero_genes);
    assert_eq!(
        def.config.to_toml_string(),
        PulsarConfig::default().to_toml_string()
    );
    let def_json = serde_json::to_string(&def.config).expect("json");
    assert!(!def_json.contains("include_zero_genes"), "{def_json}");

    let sr = parse_align_args(&ws(
        "--fasta r.fa --gtf g.gtf --single 1.fq --out-counts c.tsv --include-zero-genes -t 1",
    ))
    .expect("sr zero genes");
    assert!(sr.config.include_zero_genes);
    assert!(sr.run_spec().include_zero_genes);
    let sr_json = serde_json::to_string(&sr.config).expect("json");
    assert!(sr_json.contains("\"include_zero_genes\":true"), "{sr_json}");

    let lr = parse_align_args(&ws(
        "--fasta r.fa --gtf g.gtf --long l.fq --preset hifi --out-counts c.tsv --include-zero-genes",
    ))
    .expect("lr zero genes");
    assert!(lr.config.include_zero_genes);
}

#[test]
fn long_read_outputs_and_preset_enforcement() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    // --out-qc works with --long without --preset or --gtf.
    let qc = parse_align_args(&ws("--fasta r.fa --long l.fq --out-qc q.json")).expect("lr qc");
    assert_eq!(qc.out_qc.as_deref(), Some(Path::new("q.json")));

    // --out-counts and --out-fraser require explicit LR --preset (not default/sr).
    for bad in [
        "--fasta r.fa --long l.fq --gtf g.gtf --out-counts c.tsv",
        "--fasta r.fa --long l.fq --gtf g.gtf --preset sr --out-counts c.tsv",
        "--fasta r.fa --long l.fq --out-fraser f.tsv",
        "--fasta r.fa --long l.fq --preset sr --out-fraser f.tsv",
    ] {
        let err = parse_align_args(&ws(bad)).expect_err(bad);
        assert!(err.contains("--preset"), "{bad}: {err}");
    }

    // All three LR presets are accepted for --out-counts (with --gtf or --index) and --out-fraser.
    for preset in ["hifi", "ont-cdna", "ont-drna"] {
        let with_gtf = format!(
            "--fasta r.fa --long l.fq --preset {preset} --gtf g.gtf --out-counts c.tsv --out-fraser f.tsv --out-qc q.json"
        );
        let o = parse_align_args(&ws(&with_gtf)).expect(&with_gtf);
        assert_eq!(o.config.preset, preset);
        let with_idx =
            format!("--fasta r.fa --long l.fq --preset {preset} --index g.pidx --out-counts c.tsv");
        assert!(parse_align_args(&ws(&with_idx)).is_ok(), "{with_idx}");
    }

    // --long --out-counts without --gtf AND without --index is still rejected; SR still needs --gtf.
    for bad in [
        "--fasta r.fa --long l.fq --preset hifi --out-counts c.tsv",
        "--fasta r.fa --single 1.fq --index g.pidx --out-counts c.tsv",
    ] {
        assert!(parse_align_args(&ws(bad)).is_err(), "{bad}");
    }
}

#[test]
fn long_read_quant_flags_and_sr_only_rejections() {
    let ws = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    // QUANT_FLAGS are allowed with --long; SR-only --two-pass / --learn-single-fragment stay rejected.
    let quant_lr = parse_align_args(&ws(
        "--fasta r.fa --long l.fq --preset ont-drna --gtf g.gtf --out-counts c.tsv \
         --library-strand reverse --ase-overlap all --ase-from-calls \
         --count-ambiguous drop --count-multimappers unique",
    ))
    .expect("lr quant flags");
    assert_eq!(quant_lr.config.align.library_strand, LibraryStrand::Reverse);
    assert!(quant_lr.config.align.ase_overlap_all);
    assert!(quant_lr.config.align.ase_from_calls);
    assert!(quant_lr.config.align.count_drop_ambiguous);
    assert!(quant_lr.config.align.count_unique_only);

    for bad_sr_only in [
        "--fasta r.fa --long l.fq --two-pass",
        "--fasta r.fa --long l.fq --learn-single-fragment",
    ] {
        assert!(parse_align_args(&ws(bad_sr_only)).is_err(), "{bad_sr_only}");
    }
}

/// The options named in the bodies of the parser functions `fns` of `src`.
fn options_in(src: &'static str, fns: &[&str]) -> Vec<&'static str> {
    let mut found = Vec::new();
    for name in fns {
        let start = src.find(&format!("fn {name}(")).expect(name);
        let body = src[start..].split("\n}").next().unwrap_or_default();
        let is_option = |s: &&str| {
            s.starts_with("--")
                && s[2..]
                    .bytes()
                    .all(|b| b == b'-' || b.is_ascii_alphanumeric())
        };
        let before = found.len();
        found.extend(body.split('"').filter(is_option));
        assert!(found.len() > before, "{name} names no option");
    }
    found
}

/// #426: `--help` lists every option that the parsers accept, except second names.
#[test]
fn help_lists_every_accepted_option() {
    const SECOND_NAMES: [&str; 4] = ["--out", "--output", "--out-json", "--out-pcrm"];
    let here = include_str!("align_args.rs");
    let paths = || PATH_FLAGS.iter().flat_map(|f| f.names).copied();
    let mut align = options_in(
        here,
        &[
            "apply_shared_flag",
            "apply_bench_flag",
            "collect_layered_inputs",
            "apply_calling_flag",
            "apply_one_align_flag",
        ],
    );
    align.extend(paths().chain(QUANT_FLAGS));
    let mut bench = options_in(here, &["apply_shared_flag", "apply_bench_flag"]);
    bench.extend(paths());
    bench.extend(options_in(
        include_str!("cmd_bench.rs"),
        &["parse_bench_args"],
    ));
    bench.retain(|f| *f != "--out-fusions"); // `align` only
    let screen = ["parse_screen_override_flag", "parse_splice_screen_args"];
    for (cmd, accepted) in [
        ("align", align),
        ("bench", bench),
        (
            "index",
            options_in(here, &["apply_shared_flag", "parse_index_args"]),
        ),
        (
            "outrider",
            options_in(
                include_str!("cmd_outrider.rs"),
                &["parse_outrider_flag", "parse_outrider_args"],
            ),
        ),
        (
            "smoke",
            options_in(include_str!("main.rs"), &["parse_smoke_opts"]),
        ),
        (
            "splice-screen",
            options_in(include_str!("cmd_splice_screen.rs"), &screen),
        ),
    ] {
        let usage = crate::usage_of(cmd).expect(cmd);
        let listed: Vec<&str> = usage
            .split(|c: char| c != '-' && !c.is_ascii_alphanumeric())
            .collect();
        for flag in accepted.iter().filter(|f| f.starts_with("--")) {
            assert!(
                listed.contains(flag) || SECOND_NAMES.contains(flag),
                "pulsar {cmd} --help does not list {flag}"
            );
        }
    }
}
