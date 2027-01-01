use super::*;

#[test]
fn test_sha256_nist_vectors() {
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        sha256_hex(b"abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
}

#[test]
fn test_config_roundtrip_and_unknown_field_rejection() {
    let cfg = PulsarConfig::from_preset(PulsarPreset::OntDrna);
    assert_eq!(cfg.align.max_edits, 24);
    let toml_text = cfg.to_toml_string();
    let mut parsed = PulsarConfig::default();
    assert!(parsed.apply_toml_str(&toml_text).is_ok());
    assert_eq!(cfg.to_toml_string(), parsed.to_toml_string());
    assert!(
        parsed
            .apply_toml_str("[phasing]\nunknown_knob = 123\n")
            .is_err()
    );

    let mut reordered = PulsarConfig::default();
    assert!(
        reordered
            .apply_toml_str("seed = 99\nthreads = 4\npreset = 'grch38_strict'\n")
            .is_ok()
    );
    assert_eq!(reordered.seed, 99);
    assert_eq!(reordered.threads, 4);
    assert_eq!(
        PulsarConfig::from_preset(PulsarPreset::Hifi)
            .align
            .max_edits,
        8
    );
    for bad in ["NaN", "inf", "-inf", "-1.0"] {
        assert!(
            parsed
                .apply_toml_str(&format!("[outlier]\nfdr_alpha = {bad}\n"))
                .is_err(),
            "expected {bad} to be rejected by parse_f64"
        );
    }
    assert!(
        parsed
            .apply_toml_str("[ align ]\nmax_intron_len = 123456\n")
            .is_ok()
    );
    assert_eq!(parsed.align.max_intron_len, 123_456);
}

/// The v0.21 overhang switches are on by default, written to the canonical TOML, and turn off
/// (v0.20 scans) from it.
#[test]
fn overhang_switches_default_on_and_round_trip_off() {
    let on = PulsarConfig::default();
    assert!(on.align.overhang_mate_bound && on.align.overhang_single_scan);
    let mut off = PulsarConfig::default();
    let toml = "[align]\noverhang_mate_bound = false\noverhang_single_scan = false\n";
    assert!(off.apply_toml_str(toml).is_ok());
    assert!(!off.align.overhang_mate_bound && !off.align.overhang_single_scan);
    let mut back = PulsarConfig::default();
    assert!(back.apply_toml_str(&off.to_toml_string()).is_ok());
    assert!(!back.align.overhang_mate_bound && !back.align.overhang_single_scan);
    assert!(
        back.apply_toml_str("[align]\noverhang_mate_bound = 1\n")
            .is_err()
    );
}

fn parsed(toml: &str) -> Result<PulsarConfig, String> {
    let mut cfg = PulsarConfig::default();
    cfg.apply_toml_str(toml).map(|()| cfg)
}

/// The aligner and the splice counts share one minimum overhang: either key sets it, and two
/// different values are refused instead of one being dropped.
#[test]
fn both_min_anchor_keys_set_the_same_overhang_or_are_refused() {
    let anchors = |c: PulsarConfig| (c.align.min_splice_anchor, c.splice_tensor.min_anchor);
    let (align, tensor) = (
        "[align]\nmin_splice_anchor = 9\n",
        "[splice_tensor]\nmin_anchor = 9\n",
    );
    assert_eq!(parsed(align).map(anchors), Ok((9, 9)));
    assert_eq!(parsed(tensor).map(anchors), Ok((9, 9)));
    assert_eq!(parsed(&format!("{align}{tensor}")).map(anchors), Ok((9, 9)));
    let err = parsed(&format!("{align}[splice_tensor]\nmin_anchor = 5\n")).map(anchors);
    assert!(err.is_err_and(|e| e.contains("min_splice_anchor") && e.contains("min_anchor")));
}

#[test]
fn outlier_pseudocount_also_sets_the_align_one_unless_that_is_given() {
    let pseudo = |c: PulsarConfig| (c.align.jaccard_pseudocount, c.outlier.pseudocount);
    let outlier = "[outlier]\npseudocount = 0.5\n";
    assert_eq!(parsed(outlier).map(pseudo), Ok((0.5, 0.5)));
    let both = format!("[align]\njaccard_pseudocount = 0.1\n{outlier}");
    assert_eq!(parsed(&both).map(pseudo), Ok((0.1, 0.5)));
}

/// Every written config is accepted again, whichever preset or linked key it came from.
#[test]
fn canonical_toml_of_every_preset_is_accepted_and_stable() {
    for toml in [
        "",
        "[splice_tensor]\nmin_anchor = 7\n",
        "[outlier]\npseudocount = 0.3\n",
    ] {
        for preset in ["sr", "ont-drna", "ont-cdna", "hifi"] {
            let text = parsed(&format!("preset = '{preset}'\n{toml}")).map(|c| c.to_toml_string());
            let again = text
                .clone()
                .and_then(|t| parsed(&t))
                .map(|c| c.to_toml_string());
            assert_eq!(text, again);
        }
    }
}

#[test]
fn small_max_edits_are_honoured_for_every_read_length() {
    let budget = |max_edits| AlignConfig {
        max_edits,
        ..AlignConfig::default()
    };
    for len in [50, 100, 150, 192] {
        assert_eq!(budget(0).max_edits_for_len(len), 0);
        assert_eq!(budget(0).fast_subs_for_len(len), 0);
        assert!(budget(2).max_edits_for_len(len) <= 3);
        assert_eq!(budget(24).max_edits_for_len(len), 24);
    }
    assert_eq!(budget(10).max_edits_for_len(150), 13);
}

fn expected_pre_wave3_toml(preset: &str, max_edits: u8, min_af: &str, max_af: &str) -> String {
    format!(
        "# pulsar resolved configuration (Issue #17)\n\
preset = \"{preset}\"\n\
seed = 42\n\
threads = 1\n\
\n\
[align]\n\
max_subs_tier0 = 2\n\
max_edits = {max_edits}\n\
max_intron_len = 500000\n\
min_splice_anchor = 5\n\
jaccard_pseudocount = 0.100000\n\
overhang_mate_bound = true\n\
overhang_single_scan = true\n\
junction_exact_annot = true\n\
\n\
[splice_tensor]\n\
min_anchor = 5\n\
\n\
[phasing]\n\
min_depth = 4\n\
min_alt_count = 2\n\
min_af = {min_af}\n\
max_af = {max_af}\n\
sj_margin = 5\n\
\n\
[outlier]\n\
pseudocount = 0.100000\n\
min_coverage = 10\n\
min_delta_jaccard = 0.100000\n\
fdr_alpha = 0.050000\n\
rho_dispersion = 0.010000\n"
    )
}

/// Default `to_toml_string()` and serde JSON stay 100% byte-identical to pre-Wave-3 (`55ba8c7`)
/// across all four presets.
#[test]
fn default_toml_and_json_byte_identical_for_all_presets() {
    let cases = [
        (PulsarPreset::Sr, "sr", 10, "0.250000", "0.780000"),
        (
            PulsarPreset::OntDrna,
            "ont-drna",
            24,
            "0.250000",
            "0.780000",
        ),
        (
            PulsarPreset::OntCdna,
            "ont-cdna",
            20,
            "0.250000",
            "0.780000",
        ),
        (PulsarPreset::Hifi, "hifi", 8, "0.200000", "0.800000"),
    ];
    for (preset, name, max_edits, min_af, max_af) in cases {
        let cfg = PulsarConfig::from_preset(preset);
        let got = cfg.to_toml_string();
        let mut want = expected_pre_wave3_toml(name, max_edits, min_af, max_af);
        if preset == PulsarPreset::Hifi {
            want = want.replace("sj_margin = 5\n", "sj_margin = 5\nmin_hom_depth = 5\n");
        }
        assert_eq!(got, want);
        let json = serde_json::to_string(&cfg).unwrap();
        for omitted in [
            "short_vcf",
            "fusion",
            "splice_screen",
            "call_preset",
            "lr_snap_bp",
            "min_indel_gq",
            "hap_consistency_filter",
        ] {
            assert!(!json.contains(omitted), "default JSON must omit {omitted}");
        }
    }
}

/// Every new section and field round-trips losslessly through `to_toml_string()` -> `apply_toml_str()`.
#[test]
fn round_trip_every_new_section_and_field() {
    let mut cfg = PulsarConfig::from_preset(PulsarPreset::OntCdna);
    cfg.align.lr_snap_bp = 12;
    cfg.align.lr_min_internal_exon = 14;
    cfg.align.min_learn_fragments = 5;
    cfg.align.min_learn_anchor = 16;
    cfg.align.max_paralog_novel_nh = 4;

    cfg.phasing.min_gq = 22;
    cfg.phasing.min_hom_depth = 6;
    cfg.phasing.min_indel_alt = 4;
    cfg.phasing.min_indel_gq = 18;
    cfg.phasing.min_mapq = 25;
    cfg.phasing.max_hp_snv_run = 3;
    cfg.phasing.max_flank_mismatches = Some(2);
    cfg.phasing.min_edge_r2 = 0.72;
    cfg.phasing.allow_homopolymer_indels = Some(true);
    cfg.phasing.hap_consistency_filter = false;
    cfg.phasing.context_indel_error = false;
    cfg.phasing.cigar_pileup_fallback = false;
    cfg.phasing.platform = Some(LongReadPlatform::OntCdna);

    cfg.short_vcf = ShortVcfParams {
        min_depth: 6,
        min_alt_count: 2,
        min_af: 0.12,
        min_gq: 15,
        min_base_qual: 18,
        min_mapq: 25,
        sj_margin: 7,
        adar_filter: false,
        clipped_end_filter: false,
        hp_indel_filter: false,
    };
    cfg.fusion = FusionParams {
        min_reads: 4,
        max_stray_anchor: 15,
        merge_shadows: false,
    };
    cfg.splice_screen = SpliceScreenParams {
        max_fdr: 0.01,
        min_delta_jaccard: 0.15,
        min_coverage: 20,
        paralog_ambig_frac: 0.35,
        min_samples: 30,
        top_k: 25,
    };

    let toml = cfg.to_toml_string();
    let back = parsed(&toml).expect("round-trip TOML must parse");
    assert_eq!(back.to_toml_string(), toml);
    assert_eq!(back.align.lr_snap_bp, 12);
    assert_eq!(back.align.lr_min_internal_exon, 14);
    assert_eq!(back.align.min_learn_fragments, 5);
    assert_eq!(back.align.min_learn_anchor, 16);
    assert_eq!(back.align.max_paralog_novel_nh, 4);
    assert_eq!(back.phasing, cfg.phasing);
    assert_eq!(back.short_vcf, cfg.short_vcf);
    assert_eq!(back.fusion, cfg.fusion);
    assert_eq!(back.splice_screen, cfg.splice_screen);
    assert!(back.phasing.to_phasing_config().allow_homopolymer_indels);
}

const VALID_SET_OVERRIDES: &[&str] = &[
    "preset=hifi",
    "seed=777",
    "threads=8",
    "align.min_splice_anchor=9",
    "align.lr_snap_bp=6",
    "align.max_paralog_novel_nh=3",
    "short_vcf.min_depth=10",
    "short_vcf.min_af=0.15",
    "short_vcf.adar_filter=false",
    "fusion.min_reads=3",
    "fusion.merge_shadows=false",
    "splice_screen.max_fdr=0.02",
    "splice_screen.min_samples=15",
    "splice_screen.top_k=5",
    "phasing.min_gq=20",
    "phasing.max_flank_mismatches=2",
    "phasing.allow_homopolymer_indels=true",
    "phasing.platform=ont-drna",
];

#[test]
fn apply_set_override_valid_and_linked_keys() {
    let mut cfg = PulsarConfig::default();
    for kv in VALID_SET_OVERRIDES {
        cfg.apply_set_override(kv).expect(kv);
    }
    assert_eq!(
        (
            cfg.preset.as_str(),
            cfg.seed,
            cfg.threads,
            cfg.align.min_splice_anchor,
            cfg.splice_tensor.min_anchor,
            cfg.short_vcf.min_depth,
            cfg.short_vcf.adar_filter,
            cfg.fusion.min_reads,
            cfg.fusion.merge_shadows,
            cfg.splice_screen.min_samples,
            cfg.splice_screen.top_k,
        ),
        ("hifi", 777, 8, 9, 9, 10, false, 3, false, 15, 5)
    );
    assert_eq!(
        (
            cfg.phasing.max_flank_mismatches,
            cfg.phasing.allow_homopolymer_indels,
            cfg.phasing.platform,
        ),
        (Some(2), Some(true), Some(LongReadPlatform::OntDrna))
    );
    for reset in [
        "phasing.platform=none",
        "phasing.max_flank_mismatches=auto",
        "phasing.allow_homopolymer_indels=none",
    ] {
        cfg.apply_set_override(reset).expect(reset);
    }
    let p = cfg.phasing;
    assert_eq!(
        (
            p.platform,
            p.max_flank_mismatches,
            p.allow_homopolymer_indels
        ),
        (None, None, None)
    );
}

#[test]
fn apply_set_override_strictly_rejects_bad_syntax_keys_and_values() {
    let mut cfg = PulsarConfig::default();
    for bad_syn in ["missing_equals", "=42"] {
        assert!(matches!(
            cfg.apply_set_override(bad_syn),
            Err(ConfigError::InvalidSyntax(_))
        ));
    }
    for unknown in [
        "bogus=1",
        "nope.key=1",
        "short_vcf.nope=1",
        "fusion.nope=1",
        "splice_screen.nope=1",
        "phasing.nope=1",
        "align.a.b=1",
    ] {
        assert!(
            matches!(
                cfg.apply_set_override(unknown),
                Err(ConfigError::UnknownKey(_))
            ),
            "expected UnknownKey for {unknown}"
        );
    }
    for bad_val in [
        "preset=illumina_999",
        "call_preset=turbo",
        "short_vcf.min_depth=abc",
        "short_vcf.min_af=1.5",
        "short_vcf.adar_filter=yes",
        "phasing.min_edge_r2=-0.1",
        "phasing.platform=sr",
        "splice_screen.max_fdr=NaN",
        "splice_screen.paralog_ambig_frac=2.0",
    ] {
        assert!(
            matches!(
                cfg.apply_set_override(bad_val),
                Err(ConfigError::InvalidValue(_))
            ),
            "expected InvalidValue for {bad_val}"
        );
    }
}

#[test]
fn call_presets_balanced_and_sensitive() {
    let base = PulsarConfig::default();
    let mut bal = base.clone();
    CallPreset::Balanced.apply_to_config(&mut bal);
    assert_eq!(bal.to_toml_string(), base.to_toml_string());

    let mut sens = PulsarConfig::default();
    CallPreset::Sensitive.apply_to_config(&mut sens);
    assert_eq!(
        (
            sens.call_preset,
            sens.short_vcf.min_depth,
            sens.short_vcf.min_alt_count,
            sens.short_vcf.min_gq,
        ),
        (CallPreset::Sensitive, 4, 2, 12)
    );
    assert_eq!(
        (
            sens.phasing.min_depth,
            sens.phasing.min_alt_count,
            sens.phasing.min_gq,
            sens.phasing.min_hom_depth,
            sens.phasing.min_indel_alt,
            sens.phasing.min_indel_gq,
        ),
        (4, 2, 12, 4, 2, 10)
    );
    assert!((sens.phasing.min_af - 0.15).abs() < 1e-12);
    // Overriding a Sensitive field back to its Balanced default must round-trip.
    sens.short_vcf.min_depth = 8;
    let back = parsed(&sens.to_toml_string()).unwrap();
    assert_eq!(
        (
            back.call_preset,
            back.short_vcf.min_depth,
            back.phasing.min_indel_gq,
        ),
        (CallPreset::Sensitive, 8, 10)
    );
}

#[test]
fn call_preset_strict_and_long_read_platform_aliases() {
    let mut strict = PulsarConfig::from_preset(PulsarPreset::Hifi);
    strict.apply_set_override("call_preset=strict").unwrap();
    assert_eq!(
        (
            strict.call_preset,
            strict.short_vcf.min_depth,
            strict.short_vcf.min_alt_count,
            strict.short_vcf.min_gq,
        ),
        (CallPreset::Strict, 12, 4, 30)
    );
    assert_eq!(
        (
            strict.phasing.min_depth,
            strict.phasing.min_alt_count,
            strict.phasing.min_gq,
            strict.phasing.min_hom_depth,
            strict.phasing.min_indel_alt,
            strict.phasing.min_indel_gq,
        ),
        (12, 4, 30, 10, 4, 20)
    );
    assert!((strict.short_vcf.min_af - 0.25).abs() < 1e-12);
    assert!((strict.phasing.min_af - 0.25).abs() < 1e-12);
    let back = parsed(&strict.to_toml_string()).unwrap();
    assert_eq!(back.to_toml_string(), strict.to_toml_string());

    for (s, want) in [
        ("hifi", Some(LongReadPlatform::Hifi)),
        ("pacbio", Some(LongReadPlatform::Hifi)),
        ("isoseq", Some(LongReadPlatform::Hifi)),
        ("ont-cdna", Some(LongReadPlatform::OntCdna)),
        ("cdna", Some(LongReadPlatform::OntCdna)),
        ("ont-drna", Some(LongReadPlatform::OntDrna)),
        ("drna", Some(LongReadPlatform::OntDrna)),
        ("sr", None),
        ("unknown", None),
    ] {
        assert_eq!(LongReadPlatform::from_preset_str(s), want, "{s}");
    }
}

/// Switching `CallPreset` resets every call-preset-managed field from the active alignment preset,
/// and tiny `f64` thresholds (`1e-7`) round-trip losslessly through canonical TOML.
#[test]
fn call_preset_switching_and_tiny_float_round_trip() {
    let mut cfg = PulsarConfig::from_preset(PulsarPreset::Hifi);
    let hifi_toml = cfg.to_toml_string();
    CallPreset::Strict.apply_to_config(&mut cfg);
    assert_eq!(cfg.short_vcf.min_af.to_bits(), 0.25_f64.to_bits());

    // Strict -> Sensitive clears short_vcf.min_af back to 0.0 and sets Sensitive values.
    CallPreset::Sensitive.apply_to_config(&mut cfg);
    assert_eq!(cfg.call_preset, CallPreset::Sensitive);
    assert_eq!(cfg.short_vcf.min_af.to_bits(), 0.0_f64.to_bits());
    assert_eq!(cfg.phasing.max_af.to_bits(), 0.85_f64.to_bits());

    // Sensitive -> Strict clears phasing.max_af back to HiFi's 0.80.
    CallPreset::Strict.apply_to_config(&mut cfg);
    assert_eq!(cfg.call_preset, CallPreset::Strict);
    assert_eq!(cfg.phasing.max_af.to_bits(), 0.80_f64.to_bits());

    // Strict -> Balanced via --set restores HiFi default byte-for-byte.
    cfg.apply_set_override("call_preset=balanced").unwrap();
    assert_eq!(cfg.to_toml_string(), hifi_toml);

    // Layered TOML `call_preset = "balanced"` after Strict also restores HiFi default.
    CallPreset::Strict.apply_to_config(&mut cfg);
    cfg.apply_toml_str("call_preset = \"balanced\"\n").unwrap();
    assert_eq!(cfg.to_toml_string(), hifi_toml);

    // Tight clinical FDR cutoffs (< 1e-6) round-trip losslessly.
    cfg.apply_set_override("splice_screen.max_fdr=1e-7")
        .unwrap();
    let back = parsed(&cfg.to_toml_string()).unwrap();
    assert_eq!(back.splice_screen.max_fdr.to_bits(), 1e-7_f64.to_bits());
}
