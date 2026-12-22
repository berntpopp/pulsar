//! `KING-robust` cohort kinship from short-read VCF genotype calls (split from `short_vcf`).
use crate::short_vcf::GenotypeCall::{self, Het, HomAlt, HomRef};
use crate::short_vcf::ShortVcfRecord;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
const KINSHIP_LABELS: [&str; 5] = [
    "DUPLICATE_OR_MZ",
    "FIRST_DEGREE",
    "SECOND_DEGREE",
    "THIRD_DEGREE",
    "UNRELATED",
];
/// Categorical degree of relatedness inferred from `KING-robust` kinship coefficient $\hat{\phi}_{ij}$.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum KinshipRelation {
    DuplicateOrMonozygotic = 0,
    FirstDegree = 1,
    SecondDegree = 2,
    ThirdDegree = 3,
    Unrelated = 4,
}
impl KinshipRelation {
    /// Classify a `KING-robust` kinship coefficient $\hat{\phi}$ using standard Manichaikul et al. (2010) cutoffs.
    #[must_use]
    pub fn from_kinship(phi: f64) -> Self {
        match () {
            () if phi >= 0.354 => Self::DuplicateOrMonozygotic,
            () if phi >= 0.177 => Self::FirstDegree,
            () if phi >= 0.0884 => Self::SecondDegree,
            () if phi >= 0.0442 => Self::ThirdDegree,
            () => Self::Unrelated,
        }
    }
    /// Standard TSV string label for `--out-kinship`.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        KINSHIP_LABELS[self as usize]
    }
}
/// Pairwise `KING-robust` cohort kinship and `IBS0` relatedness summary between two samples.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KingKinshipPair {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: u32,
    pub n_het_a: u32,
    pub n_het_b: u32,
    pub n_both_het: u32,
    pub n_ibs0: u32,
    pub ibs0_rate: f64,
    pub kinship: f64,
    pub relation: KinshipRelation,
}
const MIN_KINSHIP_GQ: u8 = 20;
type SiteKey = (u8, u32, u8, u8);
fn index_called_sites(
    records: &[ShortVcfRecord],
    min_depth: u32,
    min_gq: u8,
) -> Vec<(SiteKey, GenotypeCall)> {
    let mut sites: Vec<(SiteKey, GenotypeCall)> = records
        .iter()
        .filter(|r| {
            r.is_target_site
                && r.ref_allele.is_empty()
                && r.depth >= min_depth
                && r.gq >= min_gq
                && matches!(r.gt, HomRef | Het | HomAlt)
        })
        .map(|r| {
            let (rb, ab) = (
                r.ref_base.to_ascii_uppercase(),
                r.alt_base.to_ascii_uppercase(),
            );
            ((r.chrom_id, r.pos_0b, rb, ab), r.gt)
        })
        .collect();
    sites.sort_unstable_by_key(|&(k, _)| k);
    sites.dedup_by_key(|&mut (k, _)| k);
    sites
}
fn compute_pair_kinship(
    name_a: &str,
    sites_a: &[(SiteKey, GenotypeCall)],
    name_b: &str,
    sites_b: &[(SiteKey, GenotypeCall)],
) -> KingKinshipPair {
    let (mut ia, mut ib) = (0usize, 0usize);
    let (mut shared, mut het_a, mut het_b, mut both_het, mut ibs0) = (0u32, 0u32, 0u32, 0u32, 0u32);
    while ia < sites_a.len() && ib < sites_b.len() {
        let ((ka, ga), (kb, gb)) = (sites_a[ia], sites_b[ib]);
        match ka.cmp(&kb) {
            core::cmp::Ordering::Less => ia += 1,
            core::cmp::Ordering::Greater => ib += 1,
            core::cmp::Ordering::Equal => {
                let (a_het, b_het) = (ga == Het, gb == Het);
                let opp = (ga == HomRef && gb == HomAlt) || (ga == HomAlt && gb == HomRef);
                shared += 1;
                (het_a, het_b) = (het_a + u32::from(a_het), het_b + u32::from(b_het));
                (both_het, ibs0) = (both_het + u32::from(a_het && b_het), ibs0 + u32::from(opp));
                (ia, ib) = (ia + 1, ib + 1);
            }
        }
    }
    let denom = het_a.saturating_add(het_b);
    let kinship = if denom > 0 {
        (f64::from(both_het) - 2.0 * f64::from(ibs0)) / f64::from(denom)
    } else {
        0.0
    };
    let ibs0_rate = if shared > 0 {
        f64::from(ibs0) / f64::from(shared)
    } else {
        0.0
    };
    KingKinshipPair {
        sample_a: name_a.to_owned(),
        sample_b: name_b.to_owned(),
        shared_sites: shared,
        n_het_a: het_a,
        n_het_b: het_b,
        n_both_het: both_het,
        n_ibs0: ibs0,
        ibs0_rate,
        kinship,
        relation: KinshipRelation::from_kinship(kinship),
    }
}
/// Compute pairwise Manichaikul et al. (*Bioinformatics* 2010) `KING-robust` kinship across a cohort.
#[must_use]
pub fn compute_king_kinship(
    samples: &[(String, Vec<ShortVcfRecord>)],
    min_depth: u32,
) -> Vec<KingKinshipPair> {
    let indexed: Vec<(&str, Vec<(SiteKey, GenotypeCall)>)> = samples
        .iter()
        .map(|(name, recs)| {
            (
                name.as_str(),
                index_called_sites(recs, min_depth, MIN_KINSHIP_GQ),
            )
        })
        .collect();
    let mut pairs = Vec::with_capacity((samples.len().saturating_sub(1) * samples.len()) >> 1);
    for i in 0..indexed.len() {
        for j in (i + 1)..indexed.len() {
            let (na, sa) = (indexed[i].0, &indexed[i].1);
            pairs.push(compute_pair_kinship(na, sa, indexed[j].0, &indexed[j].1));
        }
    }
    pairs
}
/// Format pairwise `KING-robust` cohort kinship results as a tab-separated table.
#[must_use]
pub fn format_kinship_tsv(pairs: &[KingKinshipPair]) -> String {
    let mut out = String::with_capacity(pairs.len() * 80 + 96);
    out.push_str("sample_a\tsample_b\tshared_sites\tn_het_a\tn_het_b\tn_both_het\tn_ibs0\tibs0_rate\tkinship\trelation\n");
    for p in pairs {
        let (sa, sb, rel) = (&p.sample_a, &p.sample_b, p.relation.as_str());
        let (sh, ha, hb, bh, ib) = (p.shared_sites, p.n_het_a, p.n_het_b, p.n_both_het, p.n_ibs0);
        let _ = writeln!(
            out,
            "{sa}\t{sb}\t{sh}\t{ha}\t{hb}\t{bh}\t{ib}\t{:.6}\t{:.6}\t{rel}",
            p.ibs0_rate, p.kinship
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_rec(pos: u32, gt: GenotypeCall, gq: u8) -> ShortVcfRecord {
        let (rc, ac) = match gt {
            HomRef => (20, 0),
            Het => (10, 10),
            HomAlt => (0, 20),
            _ => (0, 0),
        };
        ShortVcfRecord {
            chrom_id: 0,
            pos_0b: pos,
            ref_base: b'A',
            alt_base: b'G',
            ref_count: rc,
            alt_count: ac,
            depth: rc + ac,
            af: f64::from(ac) / f64::from((rc + ac).max(1)),
            gt,
            gq,
            pl: [0; 3],
            is_target_site: true,
            ref_allele: Vec::new(),
            alt_allele: Vec::new(),
            is_rna_edit: false,
            second_alt: None,
        }
    }

    #[test]
    fn low_gq_opposing_homozygote_is_filtered_from_ibs0() {
        let mut a: Vec<ShortVcfRecord> = (0..10u32).map(|i| mk_rec(i * 100, Het, 40)).collect();
        let mut b = a.clone();
        // Low-GQ opposite homozygote must be excluded so IBS0 stays 0.
        a.push(mk_rec(2_000, HomRef, 10));
        b.push(mk_rec(2_000, HomAlt, 40));
        let pairs = compute_king_kinship(&[("A".into(), a.clone()), ("B".into(), b.clone())], 8);
        assert_eq!((pairs[0].shared_sites, pairs[0].n_ibs0), (10, 0));
        assert!((pairs[0].kinship - 0.5).abs() < 1e-12);
        // High-GQ opposite homozygote is retained and counted in IBS0.
        a.push(mk_rec(3_000, HomRef, 30));
        b.push(mk_rec(3_000, HomAlt, 30));
        let pairs = compute_king_kinship(&[("A".into(), a), ("B".into(), b)], 8);
        assert_eq!((pairs[0].shared_sites, pairs[0].n_ibs0), (11, 1));
    }
}
