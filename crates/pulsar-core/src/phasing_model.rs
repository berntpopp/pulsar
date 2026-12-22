//! Genotype model and `AlignedSpan` query-length helper shared by native long-read SNV and indel
//! phasing.
use crate::fmath;
use crate::phasing::PhasingConfig;
use crate::phasing_indel_cigar::max_flank_mismatches;
use crate::splicing::AlignedSpan;
use crate::stats::ln_choose;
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
/// Per-read probability of showing one given wrong base at an SNV, for ONT reads.
const SNV_ERROR: f64 = 0.015;
/// Per-read probability of showing one given wrong allele at an indel, for ONT reads.
const INDEL_ERROR: f64 = 0.025;
/// Phred evidence that an ALT fraction is above that of the most ALT-skewed heterozygote.
const MIN_HOM_PHRED: f64 = 14.0;
/// Highest per-read rate of one given indel error, for ONT reads in a homopolymer.
const MAX_INDEL_ERROR: f64 = 0.1;
/// Phred-scaled odds of an error rate below [`MAX_INDEL_ERROR`] and any ALT fraction.
const UNKNOWN_ERROR_GQ: u8 = 10;
const LN_TO_PHRED: f64 = 10.0 / std::f64::consts::LN_10;

/// Error model of a homozygous site: the wrong-allele rate `eps` of the platform and the ALT
/// fraction `max_af` up to which a site is called heterozygous.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HomModel {
    eps: f64,
    /// Highest rate of one given indel error on the platform, at SNV and indel sites alike.
    indel_error: f64,
    max_af: f64,
}

impl HomModel {
    pub(crate) fn snv(cfg: &PhasingConfig) -> Self {
        Self::new(SNV_ERROR, cfg)
    }

    pub(crate) fn indel(cfg: &PhasingConfig) -> Self {
        Self::new(INDEL_ERROR, cfg)
    }

    /// The ONT rate scaled by the preset's mismatch tolerance per flank, so half of it on `HiFi`.
    fn new(ont_eps: f64, cfg: &PhasingConfig) -> Self {
        let mm = |c: &PhasingConfig| {
            if max_flank_mismatches(c) == 1 {
                1.0
            } else {
                2.0
            }
        };
        let scale = mm(cfg) / mm(&PhasingConfig::default());
        let eps = ont_eps * scale;
        let max_af = cfg.max_af.min(1.0 - eps);
        Self {
            eps,
            indel_error: MAX_INDEL_ERROR * scale,
            max_af,
        }
    }

    /// `true` when `alt` ALT reads and `other` reads of the best supported other allele are a
    /// homozygous ALT site seen through read errors, rather than a heterozygote. RNA allele
    /// fractions are not fixed at 0.5 (allele-specific expression), so
    /// - the ALT fraction must lie above that of the most skewed heterozygote that is still called
    ///   one ([`exceeds`]), and
    /// - the error rate must explain the other reads no worse than a free ALT fraction (BIC, one
    ///   extra parameter), so that a strongly skewed heterozygote is not taken for a homozygote at
    ///   any depth.
    ///
    /// Without any other read, [`MIN_HOM_DEPTH`] reads suffice.
    pub(crate) fn supports(&self, other: u32, alt: u32) -> bool {
        let n = other.saturating_add(alt);
        if n < MIN_HOM_DEPTH || other == 0 {
            return n >= MIN_HOM_DEPTH;
        }
        exceeds(other, alt, self.max_af) && self.is_read_error(other, alt)
    }

    /// `true` when the platform's rate of one given wrong allele explains `other` reads of it
    /// beside `alt` ALT reads no worse than a free ALT fraction (BIC, one extra parameter).
    pub(crate) fn is_read_error(&self, other: u32, alt: u32) -> bool {
        let n = other.saturating_add(alt).max(1);
        let af = f64::from(alt) / f64::from(n);
        let ll_hom = binomial_ll(other, alt, 1.0 - self.eps);
        af >= 1.0 - self.eps
            || ll_hom >= binomial_ll(other, alt, af) - 0.5 * fmath::ln(f64::from(n))
    }

    /// `true` when `n` reads that share one other sequence or shape are too many beside `alt` ALT
    /// reads for a site that is homozygous: the ALT fraction is not above that of the most skewed
    /// heterozygote.
    pub(crate) fn is_second_allele(&self, n: u32, alt: u32) -> bool {
        !exceeds(n, alt, self.max_af)
    }

    /// [`Self::hom_gq`] for `n` reads of a sequence one edit away from ALT. In a homopolymer one
    /// such sequence can be a frequent read error of unknown rate, up to [`MAX_INDEL_ERROR`] here:
    /// with every rate up to there as likely as every ALT fraction of a heterozygote, the odds are
    /// `1 / MAX_INDEL_ERROR`, unless the reads speak clearly for either.
    pub(crate) fn near_error_gq(&self, n: u32, alt: u32) -> u8 {
        let share = f64::from(n) / f64::from(n.saturating_add(alt).max(1));
        let gq = self.hom_gq(n, alt);
        if share <= self.indel_error {
            gq.max(self.skew_gq(n, alt).min(UNKNOWN_ERROR_GQ))
        } else {
            gq
        }
    }

    /// `true` when the platform's highest indel error rate explains `n` reads of a sequence one
    /// edit away from ALT better than the most skewed heterozygote does.
    pub(crate) fn is_indel_error(&self, n: u32, alt: u32) -> bool {
        binomial_ll(n, alt, 1.0 - self.indel_error) > binomial_ll(n, alt, self.max_af)
    }

    /// Phred evidence for the observed ALT fraction over that of the most skewed heterozygote.
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped"
    )]
    fn skew_gq(&self, n: u32, alt: u32) -> u8 {
        let af = f64::from(alt) / f64::from(n.saturating_add(alt).max(1));
        let gap = binomial_ll(n, alt, af) - binomial_ll(n, alt, self.max_af);
        (gap * LN_TO_PHRED).round().clamp(1.0, 99.0) as u8
    }

    /// Phred-scaled genotype quality of a homozygous call, against the best alternative: a
    /// heterozygote of unknown ALT fraction (every fraction equally likely, as expression may
    /// favour either allele) or the most skewed one that is still called heterozygous. Even
    /// without any other read the first grows only with the log of the depth: from RNA alone a
    /// heterozygote with one silent allele cannot be told from a homozygote. At least 1.
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "GQ clamped to 1..=99"
    )]
    pub(crate) fn hom_gq(&self, other: u32, alt: u32) -> u8 {
        let n = other.saturating_add(alt).max(1);
        let af = f64::from(alt) / f64::from(n);
        let ll_hom = binomial_ll(other, alt, af.max(1.0 - self.eps));
        // Integral of f^alt (1 - f)^other over f: the Beta function.
        let ll_any_het = -ln_choose(n, other) - fmath::ln(f64::from(n) + 1.0);
        let ll_skewed_het = binomial_ll(other, alt, self.max_af);
        let phred = (ll_hom - ll_any_het.max(ll_skewed_het)) * LN_TO_PHRED;
        phred.round().clamp(1.0, 99.0) as u8
    }
}

/// `true` when the ALT fraction of `alt` ALT and `other` reads is above `het_af` with
/// [`MIN_HOM_PHRED`] evidence (likelihood ratio of the observed fraction to `het_af`).
fn exceeds(other: u32, alt: u32, het_af: f64) -> bool {
    let af = f64::from(alt) / f64::from(other.saturating_add(alt).max(1));
    let gap = binomial_ll(other, alt, af) - binomial_ll(other, alt, het_af);
    af > het_af && gap * LN_TO_PHRED >= MIN_HOM_PHRED
}

/// Log-likelihood of `alt` ALT and `other` reads at ALT fraction `f`, without the constant.
fn binomial_ll(other: u32, alt: u32, f: f64) -> f64 {
    let term = |n: u32, p: f64| {
        if n == 0 {
            0.0
        } else {
            f64::from(n) * fmath::ln(p)
        }
    };
    term(alt, f) + term(other, 1.0 - f)
}

#[cfg(test)]
mod tests {
    use super::HomModel;
    use crate::phasing::PhasingConfig;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn ont() -> HomModel {
        HomModel::snv(&PhasingConfig::default())
    }

    fn hifi() -> HomModel {
        HomModel::snv(&PhasingConfig {
            max_af: 0.8,
            allow_homopolymer_indels: true,
            ..PhasingConfig::default()
        })
    }

    /// Other reads at `trials` simulated sites with ALT fraction `f` and depth `n`.
    fn others(rng: &mut ChaCha8Rng, f: f64, n: u32) -> Vec<u32> {
        let site = |rng: &mut ChaCha8Rng| (0..n).map(|_| u32::from(rng.gen_bool(1.0 - f))).sum();
        (0..4_000).map(|_| site(rng)).collect()
    }

    fn share(hits: usize) -> f64 {
        f64::from(u32::try_from(hits).unwrap_or(u32::MAX)) / 4_000.0
    }

    /// Share of sites called homozygous at ALT fraction `f` and depth `n`.
    fn hom_rate(rng: &mut ChaCha8Rng, f: f64, n: u32) -> f64 {
        let hom = others(rng, f, n);
        share(hom.iter().filter(|&&r| ont().supports(r, n - r)).count())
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
        assert!(!ont().supports(0, 7));
        assert!(ont().supports(0, 8));
        assert!(!ont().supports(1, 12));
    }

    /// LONG-4: `HiFi` tolerates fewer other reads than ONT, and a site with 90 % ALT (RNA editing,
    /// allele-specific expression) that still passes gets a `GQ` that says how weak the call is.
    #[test]
    fn hom_tolerance_and_quality_follow_the_platform_and_the_skewed_het() {
        let most = |m: HomModel, n: u32| (0..n).take_while(|&r| m.supports(r, n - r)).count();
        for n in [60, 100, 300, 1_000] {
            assert!(most(hifi(), n) < most(ont(), n), "depth {n}");
        }
        assert!(!hifi().supports(3, 57));
        let mut rng = ChaCha8Rng::seed_from_u64(4);
        for m in [ont(), hifi()] {
            for n in [20, 40, 80, 160] {
                let wrong = others(&mut rng, 0.9, n);
                let sure = wrong.iter().filter(|&&r| m.supports(r, n - r));
                let sure = sure.filter(|&&r| m.hom_gq(r, n - r) >= 20).count();
                assert!(share(sure) < 0.01, "{m:?} depth {n}: {}", share(sure));
            }
            // One other read lowers the quality, more reads of one kind raise it.
            assert!(m.hom_gq(1, 39) < m.hom_gq(0, 40));
            assert!(m.hom_gq(0, 40) < m.hom_gq(0, 400));
            // A heterozygote at `max_af` shows eight ALT reads of eight in more than 10 %.
            assert!((1..10).contains(&m.hom_gq(0, 8)));
        }
    }

    /// LONG-1, R2L-1: reads that share another sequence are a second allele from the share on that
    /// the most skewed heterozygote still has, and read errors well below it.
    #[test]
    fn recurring_reads_are_a_second_allele_unless_rare() {
        for m in [ont(), hifi()] {
            for (n, alt) in [(20, 20), (4, 8), (12, 28), (100, 100), (4, 16), (3, 9)] {
                assert!(m.is_second_allele(n, alt), "{n} beside {alt}");
                assert!(!m.is_indel_error(n, alt), "{n} beside {alt}");
            }
            for (n, alt) in [(0, 40), (1, 39), (4, 96), (40, 960)] {
                assert!(!m.is_second_allele(n, alt), "{n} beside {alt}");
                assert!(m.is_indel_error(n, alt), "{n} beside {alt}");
            }
        }
        // In a homopolymer one deleted base is a frequent error, which says little either way.
        assert!(ont().is_indel_error(10, 90));
        assert_eq!(ont().near_error_gq(10, 90), 10);
        assert_eq!(ont().near_error_gq(25, 75), 1);
        // The limit belongs to the platform, not to the kind of the site.
        let at_indel = HomModel::indel(&PhasingConfig::default());
        for (n, alt) in [(10, 90), (18, 82), (22, 98)] {
            let is_error = ont().is_indel_error(n, alt);
            assert_eq!(
                at_indel.is_indel_error(n, alt),
                is_error,
                "{n} beside {alt}"
            );
        }
        assert!(!at_indel.is_indel_error(18, 82));
    }
}
