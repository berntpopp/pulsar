//! Integration tests for PULSAR hardware smoke suite (`H1`..`H4`).

use std::path::Path;

use pulsar_eval::smoke::{
    SmokeScale, run_all_hardware_smokes, run_h1_ccd_skew_binning, run_h2_mlp_graph_traversal,
    run_h3_avx512_abridged_realign, run_h4_inline_fraser_jaccard,
};

#[test]
fn h1_ccd_skew_binning_quick_succeeds() {
    let report = run_h1_ccd_skew_binning(SmokeScale::Quick);
    assert!(report.num_keys > 0, "num_keys must be positive");
    assert!(
        report.uniform_wc_mkeys_per_sec > 0.0,
        "uniform_wc throughput must be positive"
    );
    assert!(
        report.uniform_atomic_mkeys_per_sec > 0.0,
        "uniform_atomic throughput must be positive"
    );
    assert!(
        report.zipf_wc_mkeys_per_sec > 0.0,
        "zipf_wc throughput must be positive"
    );
    assert!(
        report.zipf_atomic_mkeys_per_sec > 0.0,
        "zipf_atomic throughput must be positive"
    );
    assert!(
        report.heavy_subshards_created > 0,
        "heavy subshards must be created under Zipfian skew"
    );
    assert_ne!(report.markdown_summary(), "");
}

#[test]
fn h2_graph_mlp_quick_succeeds() {
    let report = run_h2_mlp_graph_traversal(SmokeScale::Quick);
    // Half of the queries look up a planted seed; every one of them must hit.
    assert_eq!(report.planted_hits, report.num_probes.div_ceil(2));
    assert!(
        report.observed_hits >= report.planted_hits,
        "hits {} < planted {}",
        report.observed_hits,
        report.planted_hits
    );
    assert_eq!(report.false_negative_count, 0);
    assert!(report.table_bytes > 0, "table_bytes must be positive");
    assert!(report.num_probes > 0, "num_probes must be positive");
    assert!(
        report.exact_hit_parity,
        "sync and coroutined probing must have exact hit parity"
    );
    assert!(
        report.sa_bsearch_mprobes_per_sec > 0.0,
        "sa_bsearch throughput must be positive"
    );
    assert!(
        report.sync_4k_mprobes_per_sec > 0.0,
        "sync_4k throughput must be positive"
    );
    assert!(
        report.coro24_4k_mprobes_per_sec > 0.0,
        "coro24_4k throughput must be positive"
    );
    assert!(
        report.coro24_huge2m_mprobes_per_sec > 0.0,
        "coro24_huge2m throughput must be positive"
    );
    assert_ne!(report.markdown_summary(), "");
}

#[test]
fn h3_avx512_abridged_realign_quick_succeeds() {
    let report = run_h3_avx512_abridged_realign(SmokeScale::Quick);
    assert!(report.num_reads > 0, "num_reads must be positive");
    assert!(
        report.cascade_mreads_per_sec > 0.0,
        "cascade throughput must be positive"
    );
    assert!(
        report.scalar_dp_mreads_per_sec > 0.0,
        "scalar DP throughput must be positive"
    );
    assert!(report.oracle_checked > 0, "oracle_checked must be positive");
    assert_eq!(
        report.oracle_exact_matches, report.oracle_checked,
        "cascade must match DP oracle 100%"
    );
    assert!(
        report.tier0_fraction > 0.0,
        "tier0_fraction must be positive"
    );
    assert_ne!(report.markdown_summary(), "");
}

#[test]
fn h4_inline_fraser_jaccard_quick_succeeds() {
    let repo_root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let report = run_h4_inline_fraser_jaccard(SmokeScale::Quick, &repo_root);
    assert!(
        report.synthetic_fragments > 0,
        "synthetic_fragments must be positive"
    );
    assert!(
        report.inline_mfrags_per_sec > 0.0,
        "inline throughput must be positive"
    );
    assert!(
        report.oracle_split_exact_parity,
        "oracle split exact parity must be true"
    );
    assert!(
        report.oracle_unsplit_exact_parity,
        "oracle unsplit exact parity must be true"
    );
    assert_ne!(report.markdown_summary(), "");
}

#[test]
fn full_smoke_suite_quick_succeeds() {
    let repo_root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let report = run_all_hardware_smokes(SmokeScale::Quick, &repo_root);
    assert!(report.h1.num_keys > 0);
    assert!(report.h2.exact_hit_parity);
    assert_eq!(report.h3.oracle_exact_matches, report.h3.oracle_checked);
    assert!(report.h4.oracle_split_exact_parity);
    assert!(report.h4.oracle_unsplit_exact_parity);
    assert_ne!(report.markdown_summary(), "");
}
