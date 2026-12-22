//! Diploid genotype likelihoods over REF and one or two ALT alleles, and the indel records of a site.

use serde::{Deserialize, Serialize};

use crate::short_vcf::{GenotypeCall, ShortVcfConfig, ShortVcfRecord};
use crate::short_vcf_indel::SrIndelKey;
use crate::short_vcf_span::{Carriers, RefDepth};
use crate::stats::beta_binomial_log_pmf;
use GenotypeCall::{Het, HetAlt2, HetAlts, HomAlt, HomAlt2, HomRef, Missing};

/// `(mean, overdispersion)` of the ALT fraction for `0/0`, `0/1` and `1/1`.
const DIPLOID_BB_PARAMS: [(f64, f64); 3] = [(0.005, 0.005), (0.50, 0.02), (0.995, 0.005)];

/// The second ALT allele of a multi-allelic record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecondAlt {
    pub allele: Vec<u8>,
    pub count: u32,
    pub af: f64,
    /// `PL` of `0/2`, `1/2` and `2/2`.
    pub pl: [u8; 3],
}

impl GenotypeCall {
    /// Whether the genotype carries the second ALT.
    pub(crate) const fn has_second_alt(self) -> bool {
        matches!(self, HetAlt2 | HetAlts | HomAlt2)
    }
}

impl ShortVcfRecord {
    /// Add a second ALT with `count` fragments if it bears on the genotype.
    ///
    /// The error and heterozygote terms of [`triallelic_call`] set the share it needs: its reads
    /// must fit an allele better than errors do, or leave the genotype without it less than
    /// `min_gq` ahead. That is about 1 read in 9 next to a homozygous ALT and 1 in 3 next to
    /// a het (`second_alt_needs_a_share_not_a_count`). Below that, every genotype with the allele is
    /// at least `min_gq` behind, so `GQ` over the listed alleles stands.
    pub(crate) fn consider_second_alt(
        &mut self,
        allele: Vec<u8>,
        count: u32,
        cfg: &ShortVcfConfig,
    ) {
        if count >= cfg.min_alt_count {
            let call = triallelic_call([self.ref_count, self.alt_count, count]);
            if call.0.has_second_alt() || call.1 < cfg.min_gq {
                self.set_second_alt(allele, count, call);
            }
        }
        self.is_low_gq = self.gt.is_called() && self.gq < cfg.min_gq;
    }

    /// Lower `GQ`, and with it the `PL` of the second best genotype, to at most `cap`.
    fn cap_gq(&mut self, cap: u8) {
        let second = self.second_alt.as_mut().map(|a| &mut a.pl);
        let mut pls: Vec<&mut u8> = (self.pl.iter_mut())
            .chain(second.into_iter().flatten())
            .collect();
        pls.sort_unstable();
        if let Some(least) = pls.get(1).map(|p| **p) {
            for pl in pls.into_iter().filter(|p| **p == least) {
                *pl = least.min(cap);
            }
        }
        self.gq = self.gq.min(cap);
        self.is_low_gq = true;
    }

    /// Whether the record is worth a row: enough reads, and `0/0` ruled out with the confidence
    /// that a genotype needs. Which ALT genotype it is may still be open (`is_low_gq`).
    pub(crate) fn has_certain_alt(&self, coverage: u32, cfg: &ShortVcfConfig) -> bool {
        coverage >= cfg.min_depth
            && self.alt_count >= cfg.min_alt_count
            && !matches!(self.gt, HomRef | Missing)
            && self.pl[0] >= cfg.min_gq
    }

    /// Make the record multi-allelic with the [`triallelic_call`] of its counts and `count`.
    fn set_second_alt(
        &mut self,
        allele: Vec<u8>,
        count: u32,
        (gt, gq, pl): (GenotypeCall, u8, [u8; 6]),
    ) {
        let n = f64::from((self.ref_count + self.alt_count + count).max(1));
        self.af = f64::from(self.alt_count) / n;
        (self.gt, self.gq, self.pl) = (gt, gq, [pl[0], pl[1], pl[2]]);
        self.second_alt = Some(Box::new(SecondAlt {
            allele,
            count,
            af: f64::from(count) / n,
            pl: [pl[3], pl[4], pl[5]],
        }));
    }
}

/// Compute RNA-seq overdispersed Beta-Binomial diploid genotype likelihoods `(gt, gq, pl)`.
#[must_use]
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "PL clamped to 0..=255 and GQ to 0..=99"
)]
pub fn compute_diploid_genotype_likelihoods(
    ref_count: u32,
    alt_count: u32,
) -> (GenotypeCall, u8, [u8; 3]) {
    let n = ref_count.saturating_add(alt_count);
    if n == 0 {
        return (Missing, 0, [0, 0, 0]);
    }
    let k = alt_count.min(n);
    let lls = DIPLOID_BB_PARAMS.map(|(mu, rho)| {
        let theta = (1.0 - rho) / rho;
        beta_binomial_log_pmf(k, n, mu * theta, (1.0 - mu) * theta)
    });
    let best = if lls[2] > lls[1] && lls[2] > lls[0] {
        2
    } else {
        usize::from(lls[1] >= lls[0])
    };
    let (max_ll, scale) = (lls[best], 10.0 / core::f64::consts::LN_10);
    let mut pl = lls.map(|ll| (((max_ll - ll).max(0.0) * scale).round()).clamp(0.0, 255.0) as u8);
    pl[best] = 0;
    let mut sorted = pl;
    sorted.sort_unstable();
    ([HomRef, Het, HomAlt][best], sorted[1].min(99), pl)
}

/// Diploid `(GT, GQ, PL)` from fragment counts of `[REF, ALT1, ALT2]`, `PL` in VCF order (`0/0`,
/// `0/1`, `1/1`, `0/2`, `1/2`, `2/2`). The biallelic model's terms, applied to three alleles: reads
/// of an allele that the genotype lacks are errors (homozygous term), and a heterozygote's own two
/// alleles split by its balanced term.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "PL clamped to 0..=255"
)]
pub(crate) fn triallelic_call(counts: [u32; 3]) -> (GenotypeCall, u8, [u8; 6]) {
    const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)];
    const CALLS: [GenotypeCall; 6] = [HomRef, Het, HomAlt, HetAlt2, HetAlts, HomAlt2];
    let n: u32 = counts.iter().sum();
    let bb = |k: u32, n: u32, (mu, rho): (f64, f64)| {
        let theta = (1.0 - rho) / rho;
        beta_binomial_log_pmf(k, n, mu * theta, (1.0 - mu) * theta)
    };
    let lls = PAIRS.map(|(x, y)| {
        if x == y {
            return bb(n - counts[x], n, DIPLOID_BB_PARAMS[0]);
        }
        let own = counts[x] + counts[y];
        bb(n - own, n, DIPLOID_BB_PARAMS[0]) + bb(counts[y], own, DIPLOID_BB_PARAMS[1])
    });
    let best = (1..6).fold(0, |b, i| if lls[i] > lls[b] { i } else { b });
    let scale = 10.0 / core::f64::consts::LN_10;
    let pl = lls.map(|ll| (((lls[best] - ll) * scale).round()).clamp(0.0, 255.0) as u8);
    let mut sorted = pl;
    sorted.sort_unstable();
    (CALLS[best], sorted[1].min(99), pl)
}

/// Genotype the indels `keys` (at least one, by falling ALT count) that share a normalized position
/// into at most one record, over REF and the two best supported ones. Fragments that carry any of
/// the indels are no REF observation. `coverage` is the high-quality depth at the anchor; a site
/// whose informative fragments are fewer than `min_depth` is `LowGQ`.
pub(crate) fn build_indel_site(
    keys: &[(&SrIndelKey, &Carriers)],
    reference: RefDepth,
    coverage: i64,
    cfg: &ShortVcfConfig,
) -> Option<ShortVcfRecord> {
    let &(k1, c1) = keys.first()?;
    let n1 = c1.fragments;
    let record = |ref_c: u32| {
        let dp = (keys.iter()).fold(ref_c, |dp, (_, c)| dp.saturating_add(c.fragments));
        let loc = (k1.0, k1.1, *k1.2.first()?, *k1.3.first()?);
        let call = compute_diploid_genotype_likelihoods(ref_c, n1);
        let mut rec = ShortVcfRecord::new(loc, (ref_c, n1, dp), call, false);
        (rec.ref_allele, rec.alt_allele) = (k1.2.clone(), k1.3.clone());
        rec.is_low_gq = rec.gq < cfg.min_gq;
        Some(rec)
    };
    let mut rec = record(reference.vs_first)?;
    if let Some(&(k2, c2)) = keys.get(1) {
        // One REF for both: the longer one; the other allele pair is padded with its tail.
        let ref_allele = [&k1.2, &k2.2][usize::from(k2.2.len() > k1.2.len())];
        let alt = |k: &SrIndelKey| [&k.3[..], &ref_allele[k.2.len()..]].concat();
        let mut three = record(reference.vs_two)?;
        three.consider_second_alt(alt(k2), c2.fragments, cfg);
        if three.second_alt.is_some() {
            rec = three;
            (rec.ref_allele, rec.alt_allele) = (ref_allele.clone(), alt(k1));
        }
    }
    let coverage = u32::try_from(coverage).unwrap_or(0).max(rec.depth);
    // The aligner can place a gap for the SNVs of a cluster. The ALT must be too frequent for that
    // among all reads, not only among those that rule the gap out.
    if c1.in_cluster * 2 >= n1 {
        let (_, _, pl) = compute_diploid_genotype_likelihoods(coverage.saturating_sub(n1), n1);
        if pl[0] < cfg.min_gq {
            return None;
        }
    }
    if !rec.has_certain_alt(coverage, cfg) {
        return None;
    }
    if rec.depth < cfg.min_depth {
        rec.cap_gq(cfg.min_gq.saturating_sub(1));
    }
    Some(rec)
}
