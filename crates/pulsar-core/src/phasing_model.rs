//! Genotype model and `AlignedSpan` query-length helper shared by native long-read SNV and indel
//! phasing.
use crate::fmath;
use crate::splicing::AlignedSpan;
impl AlignedSpan {
    /// Aligned query base length for this span (`matched_bases` when non-zero, else `end - start`).
    #[inline]
    #[must_use]
    pub const fn q_len(&self) -> u32 {
        if self.matched_bases > 0 {
            self.matched_bases as u32
        } else {
            self.end.saturating_sub(self.start)
        }
    }
}

/// Informative reads a homozygous call needs (H9A held-out choice, `#346`).
pub(crate) const MIN_HOM_DEPTH: u32 = 8;
/// Per-read probability of showing the wrong allele, for the homozygous SNV model.
pub(crate) const SNV_ERROR: f64 = 0.015;
/// Phred evidence a homozygous call with REF reads needs over the most ALT-skewed heterozygote.
const MIN_HOM_PHRED: f64 = 14.0;

/// `true` when `alt` ALT and `non_alt` other reads are a homozygous ALT site seen through read
/// errors of rate `eps`, rather than a heterozygote. RNA allele fractions are not fixed at 0.5
/// (allele-specific expression), so homozygosity must
/// - beat the most skewed heterozygote that is still called one (ALT fraction `max_af`) by
///   [`MIN_HOM_PHRED`], and
/// - explain the REF reads no worse than a free ALT fraction (BIC, one extra parameter), so that a
///   strongly skewed heterozygote is not taken for a homozygote at any depth.
///
/// Without any REF read, [`MIN_HOM_DEPTH`] reads suffice.
pub(crate) fn hom_alt_supported(non_alt: u32, alt: u32, eps: f64, max_af: f64) -> bool {
    let n = non_alt.saturating_add(alt);
    if n < MIN_HOM_DEPTH || non_alt == 0 {
        return n >= MIN_HOM_DEPTH;
    }
    let (r, k, n) = (f64::from(non_alt), f64::from(alt), f64::from(n));
    let ll = |f: f64| k * fmath::ln(f) + r * fmath::ln(1.0 - f);
    let ll_hom = ll(1.0 - eps);
    let af = k / n;
    (ll_hom - ll(max_af.min(1.0 - eps))) * 10.0 >= MIN_HOM_PHRED * std::f64::consts::LN_10
        && (af >= 1.0 - eps || ll_hom >= ll(af) - 0.5 * fmath::ln(n))
}

#[cfg(test)]
mod tests {
    use super::{SNV_ERROR, hom_alt_supported};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// Share of sites called homozygous at ALT fraction `f` and depth `n`.
    fn hom_rate(rng: &mut ChaCha8Rng, f: f64, n: u32) -> f64 {
        let trials = 4_000u32;
        let calls = (0..trials)
            .filter(|_| {
                let alt = (0..n).map(|_| u32::from(rng.gen_bool(f))).sum::<u32>();
                hom_alt_supported(n - alt, alt, SNV_ERROR, 0.78)
            })
            .count();
        f64::from(u32::try_from(calls).unwrap_or(u32::MAX)) / f64::from(trials)
    }

    /// LR-3: recall of a homozygous site must not fall with depth at realistic error rates, and
    /// neither balanced nor skewed heterozygotes may turn homozygous.
    #[test]
    fn hom_alt_recall_is_kept_with_depth_and_hets_stay_het() {
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        for n in [30, 100, 300, 1_500] {
            for err in [0.001, 0.003, 0.01] {
                let recall = hom_rate(&mut rng, 1.0 - err, n);
                assert!(recall > 0.93, "recall {recall} at error {err} depth {n}");
            }
            for f in [0.0, 0.02, 0.25, 0.5, 0.7] {
                assert!(hom_rate(&mut rng, f, n) < 0.001, "AF {f} depth {n}");
            }
        }
        // Strong allele-specific expression is told from errors once the depth allows it.
        assert!(hom_rate(&mut rng, 0.9, 100) < 0.05);
        assert!(hom_rate(&mut rng, 0.95, 1_500) < 0.001);
        assert!(!hom_alt_supported(0, 7, SNV_ERROR, 0.78));
        assert!(hom_alt_supported(0, 8, SNV_ERROR, 0.78));
        assert!(!hom_alt_supported(1, 12, SNV_ERROR, 0.78));
    }
}
