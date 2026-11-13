//! Multi-sample Intron-Jaccard Beta-Binomial Screen (implemented in `pulsar_core::splicing`, `#339`)
//! and locus/junction comparator metrics (`#7`).

pub use pulsar_core::quant::{
    CalledVariant, DifferentialGeneCall, ToxicExonCandidate, VariantClassification,
    compare_case_control_expression, compare_case_control_with_toxic_exons,
    detect_toxic_exons_and_nmd,
};
pub use pulsar_core::splicing::{intron_jaccard_denom, recompute_cohort_beta_binomial};
pub use pulsar_core::stats::exact_beta_binomial_two_sided_p;

pub use crate::phasing_eval::{LocusAgreementMetrics, compute_locus_agreement};
pub use crate::truth_eval::{JunctionSetComparison, compute_junction_set_comparison};
pub(crate) use crate::{harmonic_f1, ratio_f64};

/// Canonical method label for the multi-sample Intron-Jaccard outlier caller (`#10`).
pub const INTRON_JACCARD_SCREEN_LABEL: &str = "Intron-Jaccard Beta-Binomial Screen";

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_beta_binomial_handles_n_4096_and_n_20000_without_cap_inflation() {
        // #191: symmetry and mode p == 1.0 at n = 4096.
        let p_mid = exact_beta_binomial_two_sided_p(2_048, 4_096, 0.5, 0.05);
        let p_lo = exact_beta_binomial_two_sided_p(1_800, 4_096, 0.5, 0.05);
        let p_hi = exact_beta_binomial_two_sided_p(2_296, 4_096, 0.5, 0.05);
        assert!((p_mid - 1.0).abs() < 1e-12 && (p_lo - p_hi).abs() < 1e-6);

        // #220: at n = 20_000 and rho = 1e-5, k = 9_600 is > 5 sigma away (p < 1e-5),
        // whereas downscaling n to 4_096 without adjusting rho inflated p to > 0.01.
        let p_20k = exact_beta_binomial_two_sided_p(9_600, 20_000, 0.5, 1e-5);
        assert!(p_20k < 1e-5, "p_20k={p_20k}");
    }
}
