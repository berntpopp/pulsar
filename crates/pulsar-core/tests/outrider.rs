//! Own test binary: `tests/it/main.rs` is at the 700-line cap.
//! `OUTRIDER` cohort caller regressions (`#356`): held-out gene leakage, Smyth prior bias,
//! `expected_tpm` units, empty cohort.

use pulsar_core::outrider_null::moderate_variances;
use pulsar_core::quant::GeneQuantRecord;
use pulsar_core::quant_outrider::{
    FdrMethod, OutriderConfig, OutriderNull, detect_cohort_expression_outliers,
    detect_outliers_and_aberrant_samples,
};
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// The v0.21 default (`--null t`, `--fdr-method bh`): these tests pin the `t` caller, not the
/// v0.27 `nb-ae` + `by` default.
fn t_null() -> OutriderConfig {
    OutriderConfig {
        null: OutriderNull::T,
        fdr_method: FdrMethod::Bh,
        ..OutriderConfig::default()
    }
}

use pulsar_core::fmath;

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.gen_range(0.0..1.0));
    (-2.0 * fmath::ln(u)).sqrt() * fmath::cos(core::f64::consts::TAU * v)
}

fn record(g: usize, count: f64, tpm_scale: f64) -> GeneQuantRecord {
    GeneQuantRecord {
        gene_id: format!("G{g:04}"),
        gene_name: format!("N{g}"),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exonic_length: 1_000,
        raw_fragments: format!("{count:.0}").parse().unwrap_or(0),
        spliced_fragments: 0,
        cpm: 0.0,
        tpm: count * tpm_scale,
        h1_alt_count: 0,
        h2_ref_count: 0,
        ase_alt_fraction: 0.5,
        ase_p_value: 1.0,
        ase_padj_fdr: 1.0,
    }
}

/// `n` samples x `genes`; gene 0 has SD `sd0` (others 0.1..0.2) and sample 0 gets `+shift0` on it.
fn mk_cohort(
    n: usize,
    genes: usize,
    (sd0, shift0): (f64, f64),
    seed: u64,
    tpm_scale: f64,
) -> Vec<Vec<GeneQuantRecord>> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut y = vec![vec![0.0; genes]; n];
    for g in 0..genes {
        let level = rng.gen_range(7.0..11.0);
        let sd = if g == 0 { sd0 } else { rng.gen_range(0.1..0.2) };
        for row in &mut y {
            row[g] = level + sd * normal(&mut rng);
        }
    }
    y[0][0] += shift0;
    y.iter()
        .map(|r| {
            r.iter()
                .enumerate()
                .map(|(g, v)| record(g, fmath::exp2(*v).round().max(0.0), tpm_scale))
                .collect()
        })
        .collect()
}

fn all_calls() -> OutriderConfig {
    OutriderConfig {
        max_fdr: 1.0,
        ..t_null()
    }
}

#[test]
fn outrider_empty_cohort_returns_no_calls() {
    let screen = detect_outliers_and_aberrant_samples(&[], &t_null());
    let (calls, bad) = (screen.calls, screen.aberrant);
    assert!(calls.is_empty() && bad.is_empty());
}

#[test]
fn outrider_expected_tpm_is_in_tpm_units() {
    let calls =
        detect_cohort_expression_outliers(&mk_cohort(12, 200, (0.15, 0.0), 3, 5.0), &all_calls());
    let mut ratios: Vec<f64> = calls
        .iter()
        .map(|c| c.observed_tpm / c.expected_tpm)
        .collect();
    ratios.sort_by(f64::total_cmp);
    let med = ratios[ratios.len() >> 1];
    assert!(
        (med - 1.0).abs() < 0.2,
        "median observed/expected TPM = {med}"
    );
}

#[test]
fn outrider_smyth_prior_variance_is_unbiased() {
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let (g_cnt, df, d0) = (40_000usize, 6.0_f64, 4.0_f64);
    let chi2 =
        |rng: &mut ChaCha8Rng, d: usize| -> f64 { (0..d).map(|_| normal(rng).powi(2)).sum() };
    let level: Vec<f64> = (0..g_cnt).map(|_| rng.gen_range(0.0..1.0)).collect();
    // sigma^2 ~ s0^2 d0 / chi2(d0) with s0^2 = 1; s^2 = sigma^2 chi2(df) / df.
    let s2: Vec<f64> = (0..g_cnt)
        .map(|_| (d0 / chi2(&mut rng, 4)) * chi2(&mut rng, 6) / df)
        .collect();
    let (post, dtot, flag) = moderate_variances(&s2, df, &level);
    let d0_hat = dtot - df;
    let mut s0_hat: Vec<f64> = (0..g_cnt)
        .filter(|&i| !flag[i])
        .map(|i| (post[i] * dtot - df * s2[i]) / d0_hat)
        .collect();
    s0_hat.sort_by(f64::total_cmp);
    let med = s0_hat[s0_hat.len() >> 1];
    assert!(
        (med - 1.0).abs() < 0.1,
        "prior s0^2 = {med} (true 1.0, d0_hat {d0_hat:.2})"
    );
}

#[test]
fn outrider_held_out_gene_does_not_shrink_its_own_prediction() {
    // Gene 0 dominates the first factor (SD 1.5 vs 0.1..0.2): leverage ~0.87 before the fix.
    let calls =
        detect_cohort_expression_outliers(&mk_cohort(20, 300, (1.5, 8.0), 7, 1.0), &all_calls());
    let c0 = calls
        .iter()
        .find(|c| c.sample_idx == 0 && c.gene_id == "G0000");
    assert!(
        c0.is_some_and(|c| c.log2_fc > 6.0 && c.padj_fdr <= 0.05),
        "256x outlier on a high-leverage gene: {c0:?}"
    );
}
