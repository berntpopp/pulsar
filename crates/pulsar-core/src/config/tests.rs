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
