//! `KING-robust` cohort kinship from short-read VCF genotype calls (split from `short_vcf`).
//!
//! Library-only: no `pulsar` command calls this module and `--out-vcf` writes no kinship, so it is
//! covered by unit tests on synthetic genotypes only. Coefficients are the within-family estimator
//! `(N_het,het - 2 N_ibs0) / (N_het(i) + N_het(j))` of Manichaikul et al. (2010) over the autosomal
//! target SNVs called in both samples; few shared sites give a noisy coefficient, so check
//! [`KingKinshipPair::shared_sites`] before using a relation.
use crate::short_vcf::GenotypeCall::{self, Het, HomAlt, HomRef};
use crate::short_vcf::ShortVcfRecord;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
/// TSV label of a pair without an informative (heterozygous) shared site.
const NO_CALL: &str = "NO_CALL";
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
    /// TSV label used by [`format_kinship_tsv`].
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
    /// `None` without a shared site.
    pub ibs0_rate: Option<f64>,
    /// `None` if no shared site is heterozygous in either sample (the estimator is undefined).
    pub kinship: Option<f64>,
    /// `None` exactly when `kinship` is: missing data is a no-call, not [`KinshipRelation::Unrelated`].
    pub relation: Option<KinshipRelation>,
}
const MIN_KINSHIP_GQ: u8 = 20;
/// Human autosome by contig name: `chr1`..`chr22`, `1`..`22` or `RefSeq` `NC_000001`..`NC_000022`.
/// `X`/`Y`/`M` genotypes depend on sex and maternal line, and break the estimator's assumptions.
fn is_human_autosome(name: &str) -> bool {
    let num = name.strip_prefix("NC_0000").map_or_else(
        || name.strip_prefix("chr").unwrap_or(name),
        |acc| acc.split_once('.').map_or(acc, |(n, _)| n),
    );
    num.len() <= 2 && num.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n))
}
type SiteKey = (u8, u32, u8, u8);
/// Sorted genotypes at autosomal target SNVs. Sites with an RNA-editing pattern are left out: edited
/// positions look heterozygous in every sample and would raise the kinship of unrelated ones.
fn index_called_sites(
    records: &[ShortVcfRecord],
    is_autosome: &[bool],
    (min_depth, min_gq): (u32, u8),
) -> Vec<(SiteKey, GenotypeCall)> {
    let mut sites: Vec<(SiteKey, GenotypeCall)> = records
        .iter()
        .filter(|r| {
            r.is_target_site
                && !r.is_rna_edit
                && is_autosome.get(usize::from(r.chrom_id)) == Some(&true)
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
    let ratio = |num: f64, denom: u32| (denom > 0).then(|| num / f64::from(denom));
    let kinship = ratio(
        f64::from(both_het) - 2.0 * f64::from(ibs0),
        het_a.saturating_add(het_b),
    );
    KingKinshipPair {
        sample_a: name_a.to_owned(),
        sample_b: name_b.to_owned(),
        shared_sites: shared,
        n_het_a: het_a,
        n_het_b: het_b,
        n_both_het: both_het,
        n_ibs0: ibs0,
        ibs0_rate: ratio(f64::from(ibs0), shared),
        kinship,
        relation: kinship.map(KinshipRelation::from_kinship),
    }
}
/// Compute pairwise Manichaikul et al. (*Bioinformatics* 2010) `KING-robust` kinship across a cohort
/// from its human autosomal target SNVs (`chrom_names[chrom_id]` names each record's contig).
#[must_use]
pub fn compute_king_kinship(
    samples: &[(String, Vec<ShortVcfRecord>)],
    chrom_names: &[&str],
    min_depth: u32,
) -> Vec<KingKinshipPair> {
    let is_autosome: Vec<bool> = chrom_names.iter().map(|n| is_human_autosome(n)).collect();
    let indexed: Vec<(&str, Vec<(SiteKey, GenotypeCall)>)> = samples
        .iter()
        .map(|(name, recs)| {
            (
                name.as_str(),
                index_called_sites(recs, &is_autosome, (min_depth, MIN_KINSHIP_GQ)),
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
/// Format pairwise `KING-robust` cohort kinship results as a tab-separated table (`NA` and
/// `NO_CALL` where no shared site supports an estimate).
#[must_use]
pub fn format_kinship_tsv(pairs: &[KingKinshipPair]) -> String {
    let mut out = String::with_capacity(pairs.len() * 80 + 96);
    out.push_str("sample_a\tsample_b\tshared_sites\tn_het_a\tn_het_b\tn_both_het\tn_ibs0\tibs0_rate\tkinship\trelation\n");
    for p in pairs {
        let num = |x: Option<f64>| x.map_or_else(|| "NA".to_owned(), |v| format!("{v:.6}"));
        let (sa, sb, rel) = (
            &p.sample_a,
            &p.sample_b,
            p.relation.map_or(NO_CALL, KinshipRelation::as_str),
        );
        let (sh, ha, hb, bh, ib) = (p.shared_sites, p.n_het_a, p.n_het_b, p.n_both_het, p.n_ibs0);
        let (rate, phi) = (num(p.ibs0_rate), num(p.kinship));
        let _ = writeln!(
            out,
            "{sa}\t{sb}\t{sh}\t{ha}\t{hb}\t{bh}\t{ib}\t{rate}\t{phi}\t{rel}"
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
            is_low_gq: false,
            second_alt: None,
        }
    }

    fn kinship_of(
        a: Vec<ShortVcfRecord>,
        b: Vec<ShortVcfRecord>,
        names: &[&str],
    ) -> Vec<KingKinshipPair> {
        compute_king_kinship(&[("A".into(), a), ("B".into(), b)], names, 8)
    }

    #[test]
    fn no_shared_or_no_het_site_is_a_no_call_not_unrelated() {
        let disjoint = kinship_of(
            vec![mk_rec(100, Het, 40)],
            vec![mk_rec(900, Het, 40)],
            &["1"],
        );
        assert_eq!((disjoint[0].shared_sites, disjoint[0].relation), (0, None));
        let tsv = format_kinship_tsv(&disjoint);
        assert!(
            tsv.ends_with("A\tB\t0\t0\t0\t0\t0\tNA\tNA\tNO_CALL\n"),
            "{tsv}"
        );
        let hom = vec![mk_rec(100, HomAlt, 40)];
        let all_hom = kinship_of(hom.clone(), hom, &["1"]);
        assert_eq!((all_hom[0].shared_sites, all_hom[0].kinship), (1, None));
    }

    #[test]
    fn only_autosomal_unedited_sites_count() {
        let on = |chrom_id: u8, gt| ShortVcfRecord {
            chrom_id,
            ..mk_rec(100, gt, 40)
        };
        let edited = |gt| ShortVcfRecord {
            is_rna_edit: true,
            ..mk_rec(500, gt, 40)
        };
        let names = [
            "chr22",
            "chrX",
            "chrM",
            "23",
            "chr1_KI270706v1_random",
            "NC_000009.12",
        ];
        let recs =
            |gt| -> Vec<ShortVcfRecord> { (0..7).map(|c| on(c, gt)).chain([edited(gt)]).collect() };
        let pair = kinship_of(recs(Het), recs(Het), &names);
        assert_eq!((pair[0].shared_sites, pair[0].n_both_het), (2, 2));
        assert!(is_human_autosome("NC_000022.11") && !is_human_autosome("NC_000023.11"));
        assert!(!is_human_autosome("chr0") && !is_human_autosome("GL000009.2"));
    }

    #[test]
    fn low_gq_opposing_homozygote_is_filtered_from_ibs0() {
        let mut a: Vec<ShortVcfRecord> = (0..10u32).map(|i| mk_rec(i * 100, Het, 40)).collect();
        let mut b = a.clone();
        // Low-GQ opposite homozygote must be excluded so IBS0 stays 0.
        a.push(mk_rec(2_000, HomRef, 10));
        b.push(mk_rec(2_000, HomAlt, 40));
        let pairs = kinship_of(a.clone(), b.clone(), &["chr1"]);
        assert_eq!((pairs[0].shared_sites, pairs[0].n_ibs0), (10, 0));
        assert_eq!(pairs[0].kinship, Some(0.5));
        // High-GQ opposite homozygote is retained and counted in IBS0.
        a.push(mk_rec(3_000, HomRef, 30));
        b.push(mk_rec(3_000, HomAlt, 30));
        let pairs = kinship_of(a, b, &["chr1"]);
        assert_eq!((pairs[0].shared_sites, pairs[0].n_ibs0), (11, 1));
    }
}
