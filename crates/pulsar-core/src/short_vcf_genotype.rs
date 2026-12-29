//! Diploid genotype likelihoods over REF and one or two ALT alleles, and the indel records of a site.

use serde::{Deserialize, Serialize};

use crate::short_vcf::{ShortVcfConfig, ShortVcfRecord};
use crate::short_vcf_indel::SrIndelKey;
use crate::short_vcf_span::{Carriers, RefDepth};
use crate::stats::beta_binomial_log_pmf;
use GenotypeCall::{Het, HetAlt2, HetAlts, HomAlt, HomAlt2, HomRef, Missing};

/// Diploid genotype call at a short-read variant site.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GenotypeCall {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
    /// `0/2`, `1/2` and `2/2` over the record's [`ShortVcfRecord::second_alt`].
    HetAlt2 = 4,
    HetAlts = 5,
    HomAlt2 = 6,
}

impl GenotypeCall {
    /// Standard VCF `GT` string representation (`"0/0"`, `"0/1"`, `"1/2"`, `"./."`, ...).
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        ["0/0", "0/1", "1/1", "./.", "0/2", "1/2", "2/2"][self as usize]
    }
    /// Return `true` iff this genotype call is non-missing.
    #[must_use]
    pub const fn is_called(self) -> bool {
        !matches!(self, Self::Missing)
    }
    /// Whether the genotype carries the second ALT.
    pub(crate) const fn has_second_alt(self) -> bool {
        matches!(self, HetAlt2 | HetAlts | HomAlt2)
    }
}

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
        if !self.is_target_site || self.second_alt.is_some() {
            self.is_low_gq = self.gt.is_called() && self.gq < cfg.min_gq;
        }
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
            && (cfg.min_af <= 0.0 || self.af >= cfg.min_af)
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

/// Returns `(is_hp_indel, is_hp_ins)` when `key` inserts or deletes `1..=3` copies of a single
/// base `b` adjacent to a `>= 3`-bp (`>= 4` for deletions) reference homopolymer of `b`.
fn homopolymer_indel_kind(ref_seq: &[u8], key: &SrIndelKey) -> (bool, bool) {
    let (r, a) = (key.2.as_slice(), key.3.as_slice());
    let is_ins = a.len() > r.len();
    let diff = if is_ins {
        a.get(r.len()..)
    } else {
        r.get(a.len()..)
    };
    let Some(bases) = diff.filter(|b| (1..=3).contains(&b.len())) else {
        return (false, false);
    };
    let b = bases[0].to_ascii_uppercase();
    if !bases[1..].iter().all(|x| x.to_ascii_uppercase() == b) {
        return (false, false);
    }
    let start = key.1 as usize + 1;
    let run = ref_seq
        .get(start..)
        .unwrap_or(&[])
        .iter()
        .take_while(|x| x.to_ascii_uppercase() == b)
        .count();
    let is_hp = if is_ins { run >= 3 } else { run >= 4 };
    (is_hp, is_hp && is_ins)
}

/// Genotype the indels `keys` (at least one, by falling ALT count) that share a normalized position
/// into at most one record, over REF and the two best supported ones. Fragments that carry any of
/// the indels are no REF observation. `coverage` is the high-quality depth at the anchor; a site
/// whose informative fragments are fewer than `min_depth` is `LowGQ`.
pub(crate) fn build_indel_site(
    keys: &[(&SrIndelKey, &Carriers)],
    reference: RefDepth,
    (ref_seq, coverage): (&[u8], i64),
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
        let tot2 = reference
            .vs_two
            .saturating_add(n1)
            .saturating_add(c2.fragments);
        // Homopolymer polymerase stutter (<25% share) must not turn a hom indel into 1/2 (#403).
        let hp_stutter = cfg.hp_indel_filter
            && homopolymer_indel_kind(ref_seq, k2).0
            && c2.fragments.saturating_mul(4) < tot2;
        if !hp_stutter {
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
    }
    let coverage = u32::try_from(coverage).unwrap_or(0).max(rec.depth);
    // Low-VAF +1..+3 bp homopolymer insertions (<25% spanning or <10% anchor depth when REF reads
    // exist) are RT/PCR slippage noise rather than germline indels (#403).
    if cfg.hp_indel_filter
        && homopolymer_indel_kind(ref_seq, k1).1
        && (n1.saturating_mul(4) < rec.ref_count.saturating_add(n1)
            || (rec.ref_count > 0 && n1.saturating_mul(10) < coverage))
    {
        return None;
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_carriers(fragments: u32) -> Carriers {
        let mut c = Carriers::default();
        c.fragments = fragments;
        c
    }

    /// Issue #403: low-VAF +1..+3 bp homopolymer insertions (<25% spanning or <10% anchor depth)
    /// and <25% homopolymer stutter next to a 1/1 indel must not emit false PASS calls, while real
    /// het/hom homopolymer indels and balanced 1/2 compound hets remain PASS.
    #[test]
    fn homopolymer_insertion_slippage_and_secondary_stutter_are_filtered() {
        let cfg = ShortVcfConfig::default();
        let ref_seq = b"ACGTACGTACAAAAAAAAACGTACGT"; // anchor C at pos 9, 9-bp A run at 10..19
        let ins1: SrIndelKey = (0, 9, b"C".to_vec(), b"CA".to_vec());
        let ins2: SrIndelKey = (0, 9, b"C".to_vec(), b"CAA".to_vec());
        let del1: SrIndelKey = (0, 9, b"CA".to_vec(), b"C".to_vec());
        let c5 = mk_carriers(5);
        let c67 = mk_carriers(67);
        let c20 = mk_carriers(20);
        let c131 = mk_carriers(131);
        let c23 = mk_carriers(23);
        let c28 = mk_carriers(28);
        let rd = |n| RefDepth {
            vs_first: n,
            vs_two: n,
        };
        // Low-VAF homopolymer insertion noise (AD=16,5 -> 23.8% and AD=363,67 -> 15.6%) dropped.
        assert!(build_indel_site(&[(&ins1, &c5)], rd(16), (ref_seq, 21), &cfg).is_none());
        assert!(build_indel_site(&[(&ins1, &c67)], rd(363), (ref_seq, 430), &cfg).is_none());
        // Low anchor-coverage fraction (<10% of 250 anchor reads) with REF reads dropped.
        assert!(build_indel_site(&[(&ins1, &c20)], rd(50), (ref_seq, 250), &cfg).is_none());
        // Real het (20/40 = 50%) and hom (20/20 = 100%) homopolymer insertions stay PASS.
        let het = build_indel_site(&[(&ins1, &c20)], rd(20), (ref_seq, 40), &cfg).expect("het");
        assert_eq!((het.gt, het.is_low_gq), (Het, false));
        let hom = build_indel_site(&[(&ins1, &c20)], rd(0), (ref_seq, 20), &cfg).expect("hom");
        assert_eq!((hom.gt, hom.is_low_gq), (HomAlt, false));
        // Secondary homopolymer stutter (AD=2,131,23 -> 14.7%) must not turn 1/1 into 1/2.
        let st = build_indel_site(
            &[(&ins1, &c131), (&ins2, &c23)],
            rd(2),
            (ref_seq, 156),
            &cfg,
        )
        .expect("hom with stutter");
        assert_eq!(
            (st.gt, st.second_alt.is_none(), st.is_low_gq),
            (HomAlt, true, false)
        );
        // Balanced compound het at a homopolymer (AD=0,30,28) still calls 1/2 PASS.
        let c30 = mk_carriers(30);
        let ch = build_indel_site(&[(&ins1, &c30), (&del1, &c28)], rd(0), (ref_seq, 58), &cfg)
            .expect("compound het");
        assert_eq!(
            (ch.gt, ch.second_alt.is_some(), ch.is_low_gq),
            (HetAlts, true, false)
        );
        // Disabling hp_indel_filter admits HP insertion slippage and secondary HP stutter.
        let no_hp = ShortVcfConfig {
            hp_indel_filter: false,
            ..cfg
        };
        assert!(build_indel_site(&[(&ins1, &c5)], rd(16), (ref_seq, 21), &no_hp).is_some());
        let st_off = build_indel_site(
            &[(&ins1, &c131), (&ins2, &c23)],
            rd(2),
            (ref_seq, 156),
            &no_hp,
        )
        .expect("stutter unfiltered");
        assert!(st_off.second_alt.is_some());
        // min_af filters low-VAF indels even with hp_indel_filter disabled.
        let af_cut = ShortVcfConfig {
            min_af: 0.30,
            ..no_hp
        };
        assert!(build_indel_site(&[(&ins1, &c5)], rd(16), (ref_seq, 21), &af_cut).is_none());
    }
}
