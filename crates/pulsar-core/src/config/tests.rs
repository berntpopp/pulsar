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
