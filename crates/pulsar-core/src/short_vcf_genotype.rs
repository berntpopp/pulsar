//! Diploid genotype likelihoods over REF and one or two ALT alleles, and the indel records of a site.

use serde::{Deserialize, Serialize};

use crate::short_vcf::{GenotypeCall, ShortVcfConfig, ShortVcfRecord};
use crate::short_vcf_indel::{SrIndelKey, build_sr_indel_record};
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
    /// Make the record multi-allelic with the [`triallelic_call`] of its counts and `count`.
    pub(crate) fn set_second_alt(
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

/// Genotype the indels `keys` (at least one) that share a normalized position into at most one
/// record, over REF and the two best supported ones. `probes` are the `(ref, non-ref)` HQ base depths at
/// `pos` (insertions) and `pos + 1` (deletions).
pub(crate) fn build_indel_site(
    keys: &mut [(&SrIndelKey, (u32, u32))],
    probes: ((i64, u32), (i64, u32)),
    cfg: &ShortVcfConfig,
) -> Option<ShortVcfRecord> {
    let is_del = |k: &SrIndelKey| k.2.len() > k.3.len();
    let probe = |del: bool| if del { probes.1 } else { probes.0 };
    keys.sort_by_key(|(_, c)| core::cmp::Reverse(c.0)); // stable: key order on ties
    let (k1, (n1, ov1)) = *keys.first()?;
    let second = keys.get(1).filter(|(_, c)| c.0 >= cfg.min_alt_count);
    let Some(&(k2, (n2, ov2))) = second else {
        return build_sr_indel_record(k1, (n1, ov1), probe(is_del(k1)), cfg);
    };
    // Fragments of either indel that were counted at the probe. An insertion's bases lie before
    // `pos + 1`, so all its fragments are in a deletion's probe.
    let (del1, del2) = (is_del(k1), is_del(k2));
    let ov = match (del1, del2) {
        (true, false) => ov1 + n2,
        (false, true) => n1 + ov2,
        _ => ov1 + ov2,
    };
    let (ref_d, alt_d) = probe(del1 || del2);
    let depth = u32::try_from(ref_d.max(0)).unwrap_or(u32::MAX);
    let ref_c = depth.saturating_add(alt_d).saturating_sub(ov);
    let call = triallelic_call([ref_c, n1, n2]);
    let dp = ref_c.saturating_add(n1).saturating_add(n2);
    if call.1 < cfg.min_gq || dp < cfg.min_depth {
        return None;
    }
    if !call.0.has_second_alt() {
        return build_sr_indel_record(k1, (n1, 0), (i64::from(ref_c), 0), cfg);
    }
    // One REF for both: the longer one; the other allele pair is padded with its tail.
    let ref_allele = [&k1.2, &k2.2][usize::from(k2.2.len() > k1.2.len())];
    let alt = |k: &SrIndelKey| [&k.3[..], &ref_allele[k.2.len()..]].concat();
    let (&rb, a1) = (ref_allele.first()?, alt(k1));
    let loc = (k1.0, k1.1, rb, *a1.first()?);
    let mut rec = ShortVcfRecord::new(loc, (ref_c, n1, dp), (HomRef, 0, [0; 3]), false);
    rec.set_second_alt(alt(k2), n2, call);
    (rec.ref_allele, rec.alt_allele) = (ref_allele.clone(), a1);
    Some(rec)
}
