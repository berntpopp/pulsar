//! Cohort-level paralog junction grouping (`#408`) applied pre-`drop_unsplit_junctions`.
//!
//! Enforces the `ambiguous / split >= 0.5` gate (`2 * ambiguous >= split`) so genuinely ambiguous
//! paralog introns (e.g. `SMN1_I5`/`SMN2_I5`) pool cleanly with deduplicated `(D_G, A_G)` site
//! denominators, while low-ambiguity paralogs separated by sequence variants (`SMN1_I6` ~1%,
//! `SMN1_I7` ~20-28% via `c.840C>T`) remain unmerged.

use std::collections::{BTreeMap, BTreeSet};

use pulsar_core::splicing::{
    AMBIGUOUS_UNKNOWN, DEFAULT_JACCARD_PSEUDOCOUNT, Fraser2JaccardRow, PackedJunctionKey,
    intron_jaccard_denom,
};

type Site = (u8, u32);
type SiteAbsorb = BTreeMap<Site, Site>;

/// Cohort paralog ambiguity predicate `ambiguous / split >= min_frac` (exact integer `2 * ambig >= split`
/// when `min_frac == 0.5` for bit-identical defaults).
#[inline]
#[must_use]
pub(super) fn is_paralog_ambiguous_with_frac(ambig: u64, split: u64, min_frac: f64) -> bool {
    if split == 0 {
        return false;
    }
    if min_frac.to_bits() == 0.5_f64.to_bits() {
        return ambig.saturating_mul(2) >= split;
    }
    #[expect(clippy::cast_precision_loss, reason = "cohort split totals ratio")]
    let frac = (ambig as f64) / (split as f64);
    frac >= min_frac
}

/// Per-junction `(known_split, total_ambig)` summed across all samples with known ambiguity.
fn cohort_ambiguity_totals(
    cohort: &[Vec<Fraser2JaccardRow>],
) -> BTreeMap<PackedJunctionKey, (u64, u64)> {
    let mut totals = BTreeMap::<PackedJunctionKey, (u64, u64)>::new();
    for rows in cohort {
        for r in rows {
            if r.ambiguous_split != AMBIGUOUS_UNKNOWN {
                let entry = totals.entry(r.key).or_default();
                entry.0 = entry.0.saturating_add(u64::from(r.split_count));
                entry.1 = entry.1.saturating_add(u64::from(r.ambiguous_split));
            }
        }
    }
    totals
}

/// Pool qualifying paralog groups (`ambiguous / split >= 0.5`) across `cohort` pre-`drop_unsplit_junctions`,
/// returning deterministic `BTreeMap` paralog group IDs (`PG_0001`, ...).
#[cfg(test)]
pub(super) fn group_cohort_paralogs(
    cohort: &mut [Vec<Fraser2JaccardRow>],
    explicit_groups: &BTreeMap<PackedJunctionKey, String>,
) -> BTreeMap<PackedJunctionKey, String> {
    group_cohort_paralogs_with_frac(cohort, explicit_groups, 0.5)
}

/// Pool qualifying paralog groups (`ambiguous / split >= min_frac`) across `cohort`
/// pre-`drop_unsplit_junctions`, returning deterministic `BTreeMap` group IDs (`PG_0001`, ...).
pub(super) fn group_cohort_paralogs_with_frac(
    cohort: &mut [Vec<Fraser2JaccardRow>],
    explicit_groups: &BTreeMap<PackedJunctionKey, String>,
    min_frac: f64,
) -> BTreeMap<PackedJunctionKey, String> {
    let totals = cohort_ambiguity_totals(cohort);
    let mut by_label = BTreeMap::<&str, BTreeSet<PackedJunctionKey>>::new();
    for (k, label) in explicit_groups {
        by_label.entry(label.as_str()).or_default().insert(*k);
    }

    let mut remap = BTreeMap::<PackedJunctionKey, PackedJunctionKey>::new();
    let mut pooled_canons = BTreeSet::<PackedJunctionKey>::new();
    for members in by_label.into_values().filter(|m| m.len() >= 2) {
        let (g_split, g_ambig, ambig_mem_split) =
            members.iter().fold((0u64, 0u64, 0u64), |(s, a, ms), k| {
                let (ks, ka) = totals.get(k).copied().unwrap_or((0, 0));
                let mem = if is_paralog_ambiguous_with_frac(ka, ks, min_frac) {
                    ks
                } else {
                    0
                };
                (
                    s.saturating_add(ks),
                    a.saturating_add(ka),
                    ms.saturating_add(mem),
                )
            });
        let qualifies = is_paralog_ambiguous_with_frac(g_ambig, g_split, min_frac)
            || is_paralog_ambiguous_with_frac(ambig_mem_split, g_split, min_frac);
        if qualifies && let Some(&canon) = members.first() {
            pooled_canons.insert(canon);
            for k in members {
                remap.insert(k, canon);
            }
        }
    }

    if !remap.is_empty() {
        let absorbed = absorbed_sites(&remap);
        for rows in cohort.iter_mut() {
            pool_sample_rows(rows, &remap, &absorbed);
        }
    }

    let post_totals = if remap.is_empty() {
        totals
    } else {
        cohort_ambiguity_totals(cohort)
    };
    let mut flagged = pooled_canons;
    for (k, (sp, am)) in post_totals {
        if is_paralog_ambiguous_with_frac(am, sp, min_frac) {
            flagged.insert(k);
        }
    }
    flagged
        .into_iter()
        .enumerate()
        .map(|(i, k)| (k, format!("PG_{:04}", i + 1)))
        .collect()
}

struct GroupAcc {
    split: u32,
    ambig: u32,
    has_known_ambig: bool,
    h1: u32,
    h2: u32,
    seen_d: BTreeMap<Site, u32>,
    seen_a: BTreeMap<Site, u32>,
}

impl GroupAcc {
    fn new() -> Self {
        Self {
            split: 0,
            ambig: 0,
            has_known_ambig: false,
            h1: 0,
            h2: 0,
            seen_d: BTreeMap::new(),
            seen_a: BTreeMap::new(),
        }
    }

    fn add(&mut self, r: &Fraser2JaccardRow) {
        self.split = self.split.saturating_add(r.split_count);
        if r.ambiguous_split != AMBIGUOUS_UNKNOWN {
            self.has_known_ambig = true;
            self.ambig = self.ambig.saturating_add(r.ambiguous_split);
        }
        self.h1 = self.h1.saturating_add(r.h1_alt_count);
        self.h2 = self.h2.saturating_add(r.h2_ref_count);
        let d_site = (r.key.chrom_id(), r.key.donor_pos());
        let a_site = (r.key.chrom_id(), r.key.acceptor_pos());
        self.seen_d
            .entry(d_site)
            .and_modify(|v| *v = (*v).max(r.unsplit_donor))
            .or_insert(r.unsplit_donor);
        self.seen_a
            .entry(a_site)
            .and_modify(|v| *v = (*v).max(r.unsplit_acceptor))
            .or_insert(r.unsplit_acceptor);
    }

    fn into_row(self, key: PackedJunctionKey) -> Fraser2JaccardRow {
        let ambiguous_split = if self.has_known_ambig {
            self.ambig.min(self.split)
        } else {
            AMBIGUOUS_UNKNOWN
        };
        Fraser2JaccardRow {
            key,
            split_count: self.split,
            ambiguous_split,
            h1_alt_count: self.h1,
            h2_ref_count: self.h2,
            donor_split_sum: 0,
            acceptor_split_sum: 0,
            unsplit_donor: self
                .seen_d
                .values()
                .fold(0u32, |acc, &v| acc.saturating_add(v)),
            unsplit_acceptor: self
                .seen_a
                .values()
                .fold(0u32, |acc, &v| acc.saturating_add(v)),
            jaccard: 0.0,
        }
    }
}

/// Donor and acceptor sites of pooled copies -> those of the reported copy. For the whole cohort: a
/// sample without reads on a pooled copy still needs its sites for the other junctions there.
fn absorbed_sites(
    remap: &BTreeMap<PackedJunctionKey, PackedJunctionKey>,
) -> (SiteAbsorb, SiteAbsorb) {
    let (mut donors, mut acceptors) = (SiteAbsorb::new(), SiteAbsorb::new());
    for (k, canon) in remap {
        let (chrom, to) = (k.chrom_id(), canon.chrom_id());
        if (chrom, k.donor_pos()) != (to, canon.donor_pos()) {
            donors.insert((chrom, k.donor_pos()), (to, canon.donor_pos()));
        }
        if (chrom, k.acceptor_pos()) != (to, canon.acceptor_pos()) {
            acceptors.insert((chrom, k.acceptor_pos()), (to, canon.acceptor_pos()));
        }
    }
    (donors, acceptors)
}

fn pool_sample_rows(
    rows: &mut Vec<Fraser2JaccardRow>,
    remap: &BTreeMap<PackedJunctionKey, PackedJunctionKey>,
    (absorbed_d, absorbed_a): &(SiteAbsorb, SiteAbsorb),
) {
    let mut pooled = BTreeMap::<PackedJunctionKey, GroupAcc>::new();
    let mut out = Vec::with_capacity(rows.len());

    for r in rows.drain(..) {
        if let Some(&canon) = remap.get(&r.key) {
            pooled.entry(canon).or_insert_with(GroupAcc::new).add(&r);
        } else {
            out.push(r);
        }
    }
    for (canon, acc) in pooled {
        out.push(acc.into_row(canon));
    }
    out.sort_unstable_by_key(|r| r.key);
    recompute_site_sums_and_jaccard(&mut out, absorbed_d, absorbed_a);
    *rows = out;
}

fn recompute_site_sums_and_jaccard(
    rows: &mut [Fraser2JaccardRow],
    absorbed_d: &SiteAbsorb,
    absorbed_a: &SiteAbsorb,
) {
    let (mut donors, mut acceptors) = (BTreeMap::<Site, u32>::new(), BTreeMap::<Site, u32>::new());
    for r in rows.iter() {
        let d_site = (r.key.chrom_id(), r.key.donor_pos());
        let a_site = (r.key.chrom_id(), r.key.acceptor_pos());
        let eff_d = absorbed_d.get(&d_site).copied().unwrap_or(d_site);
        let eff_a = absorbed_a.get(&a_site).copied().unwrap_or(a_site);
        let d_sum = donors.entry(eff_d).or_default();
        *d_sum = d_sum.saturating_add(r.split_count);
        let a_sum = acceptors.entry(eff_a).or_default();
        *a_sum = a_sum.saturating_add(r.split_count);
    }
    let c = DEFAULT_JACCARD_PSEUDOCOUNT;
    for r in rows.iter_mut() {
        let d_site = (r.key.chrom_id(), r.key.donor_pos());
        let a_site = (r.key.chrom_id(), r.key.acceptor_pos());
        let eff_d = absorbed_d.get(&d_site).copied().unwrap_or(d_site);
        let eff_a = absorbed_a.get(&a_site).copied().unwrap_or(a_site);
        r.donor_split_sum = donors.get(&eff_d).copied().unwrap_or(0);
        r.acceptor_split_sum = acceptors.get(&eff_a).copied().unwrap_or(0);
        let denom_raw = intron_jaccard_denom(r);
        r.jaccard = if denom_raw > 0 {
            (f64::from(r.split_count) + c) / (f64::from(denom_raw) + 2.0 * c)
        } else {
            0.0
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::splicing::{SpliceStrand, drop_unsplit_junctions};

    fn key(c: u8, d: u32, a: u32) -> PackedJunctionKey {
        PackedJunctionKey::new(c, d, a, SpliceStrand::Forward).expect("valid key")
    }

    fn row(k: PackedJunctionKey, split: u32, ambig: u32, ud: u32, ua: u32) -> Fraser2JaccardRow {
        let denom = split + ud + ua;
        Fraser2JaccardRow {
            key: k,
            split_count: split,
            ambiguous_split: ambig,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: split,
            acceptor_split_sum: split,
            unsplit_donor: ud,
            unsplit_acceptor: ua,
            jaccard: if denom > 0 {
                (f64::from(split) + DEFAULT_JACCARD_PSEUDOCOUNT)
                    / (f64::from(denom) + 2.0 * DEFAULT_JACCARD_PSEUDOCOUNT)
            } else {
                0.0
            },
        }
    }

    #[test]
    fn pools_i5_above_half_ambig_while_keeping_exon7_i6_i7_unmerged() {
        let (smn1_i5, smn2_i5) = (key(0, 5_000, 6_100), key(0, 105_000, 106_100));
        let (smn1_i6, smn2_i6) = (key(0, 6_280, 7_880), key(0, 106_280, 107_880));
        let (smn1_i7, smn2_i7) = (key(0, 7_934, 9_134), key(0, 107_934, 109_134));
        let mut explicit = BTreeMap::new();
        for (k, g) in [
            (smn1_i5, "SMN_I5"),
            (smn2_i5, "SMN_I5"),
            (smn1_i6, "SMN_I6"),
            (smn2_i6, "SMN_I6"),
            (smn1_i7, "SMN_I7"),
            (smn2_i7, "SMN_I7"),
        ] {
            explicit.insert(k, g.to_owned());
        }
        // SMN1_I5 (90% ambig) + SMN2_I5 (0% ambig) => group ~78% >= 50% (POOL).
        // SMN1_I6 (1% ambig) + SMN2_I6 (0% ambig) => group 0.5% < 50% (UNMERGED).
        // SMN1_I7 (25% ambig) + SMN2_I7 (0% ambig) => group 21.7% < 50% (UNMERGED, c.840C>T safe).
        let mut cohort = vec![
            vec![
                row(smn1_i5, 200, 180, 10, 4),
                row(smn2_i5, 30, 0, 2, 1),
                row(smn1_i6, 200, 2, 5, 5),
                row(smn2_i6, 200, 0, 5, 5),
                row(smn1_i7, 200, 50, 8, 6),
                row(smn2_i7, 30, 0, 2, 1),
            ];
            4
        ];

        let pgs = group_cohort_paralogs(&mut cohort, &explicit);
        assert_eq!(pgs.len(), 1);
        assert_eq!(pgs.get(&smn1_i5).map(String::as_str), Some("PG_0001"));
        assert!(!pgs.contains_key(&smn1_i6) && !pgs.contains_key(&smn1_i7));

        let s0 = &cohort[0];
        let find = |k| s0.iter().find(|r| r.key == k);
        let p5 = find(smn1_i5).expect("pooled SMN1_I5");
        assert!(find(smn2_i5).is_none(), "SMN2_I5 pooled into SMN1_I5");
        assert_eq!(
            (
                p5.split_count,
                p5.ambiguous_split,
                p5.unsplit_donor,
                p5.unsplit_acceptor
            ),
            (230, 180, 12, 5)
        );
        // Exon 7 flanking introns stay strictly unmerged.
        assert_eq!(find(smn1_i6).map(|r| r.split_count), Some(200));
        assert_eq!(find(smn2_i6).map(|r| r.split_count), Some(200));
        assert_eq!(find(smn1_i7).map(|r| r.split_count), Some(200));
        assert_eq!(find(smn2_i7).map(|r| r.split_count), Some(30));
    }

    #[test]
    fn dedups_shared_dg_ag_sites_and_preserves_unsplit_pre_drop() {
        // Two paralog copies: copy2 has split=0 in ALL samples but unsplit_donor=15 (IR reads).
        // Pre-drop_unsplit_junctions pooling must fold copy2's unsplit=15 into copy1 before drop.
        let copy1 = key(0, 1_000, 2_000);
        let copy2 = key(0, 51_000, 52_000);
        let sibling_on_copy2 = key(0, 51_000, 53_000);
        let mut explicit =
            BTreeMap::from([(copy1, String::from("G1")), (copy2, String::from("G1"))]);
        let mut cohort = vec![
            vec![
                row(copy1, 80, 75, 10, 5),
                row(copy2, 0, 0, 15, 3),
                row(sibling_on_copy2, 20, 0, 15, 2),
            ],
            vec![row(copy1, 100, 95, 4, 2), row(copy2, 0, 0, 6, 1)],
        ];
        let _ = group_cohort_paralogs(&mut cohort, &explicit);
        drop_unsplit_junctions(&mut cohort);
        let r0 = cohort[0].iter().find(|r| r.key == copy1).expect("copy1");
        assert_eq!((r0.unsplit_donor, r0.unsplit_acceptor), (25, 8));
        assert_eq!(
            r0.donor_split_sum, 100,
            "80 pooled + 20 sibling on copy2 donor"
        );
        assert_eq!(intron_jaccard_denom(r0), 80 + 20 + 25 + 8);

        // Shared donor site inside the same group must NOT double-count unsplit_donor.
        let shared_d_a = key(0, 1_000, 2_000);
        let shared_d_b = key(0, 1_000, 2_100);
        explicit = BTreeMap::from([
            (shared_d_a, String::from("G2")),
            (shared_d_b, String::from("G2")),
        ]);
        let mut cohort2 = vec![vec![
            row(shared_d_a, 60, 55, 12, 4),
            row(shared_d_b, 40, 35, 12, 6),
        ]];
        let _ = group_cohort_paralogs(&mut cohort2, &explicit);
        let pooled = &cohort2[0][0];
        assert_eq!(pooled.split_count, 100);
        assert_eq!(pooled.unsplit_donor, 12, "shared donor u_d deduped");
        assert_eq!(pooled.unsplit_acceptor, 10, "distinct acceptors summed");
    }

    #[test]
    fn legacy_unknown_ambiguity_tables_remain_unmerged() {
        let (k1, k2) = (key(0, 1_000, 2_000), key(0, 51_000, 52_000));
        let explicit = BTreeMap::from([(k1, String::from("G")), (k2, String::from("G"))]);
        let mut cohort = vec![vec![
            row(k1, 100, AMBIGUOUS_UNKNOWN, 5, 5),
            row(k2, 40, AMBIGUOUS_UNKNOWN, 2, 2),
        ]];
        let pgs = group_cohort_paralogs(&mut cohort, &explicit);
        assert!(pgs.is_empty());
        assert_eq!(cohort[0].len(), 2);
    }

    #[test]
    fn absorbed_donor_propagates_pooled_splits_to_unpooled_sibling_and_shared_groups() {
        // Two pooled groups share canonical donor 1_000 and absorbed donor 51_000:
        // G1 = {SMN1_I2 (1000->2000), SMN2_I2 (51000->52000)} (split 80 + 20 = 100)
        // G2 = {SMN1_E3skip (1000->3000), SMN2_E3skip (51000->53000)} (split 40 + 10 = 50)
        // Plus unpooled sibling SMN2_cryp (51000->52500, split 25) sitting at absorbed donor 51000.
        let (g1_a, g1_b) = (key(0, 1_000, 2_000), key(0, 51_000, 52_000));
        let (g2_a, g2_b) = (key(0, 1_000, 3_000), key(0, 51_000, 53_000));
        let sibling = key(0, 51_000, 52_500);
        let explicit = BTreeMap::from([
            (g1_a, String::from("I2")),
            (g1_b, String::from("I2")),
            (g2_a, String::from("E3SKIP")),
            (g2_b, String::from("E3SKIP")),
        ]);
        let mut cohort = vec![vec![
            row(g1_a, 80, 75, 0, 0),
            row(g1_b, 20, 0, 0, 0),
            row(g2_a, 40, 35, 0, 0),
            row(g2_b, 10, 0, 0, 0),
            row(sibling, 25, 0, 0, 0),
        ]];
        let _ = group_cohort_paralogs(&mut cohort, &explicit);
        let find = |k| cohort[0].iter().find(|r| r.key == k).expect("present");
        let (r1, r2, rs) = (find(g1_a), find(g2_a), find(sibling));
        // Effective donor sum = 100 (G1) + 50 (G2) + 25 (sibling) = 175 for ALL three!
        assert_eq!(r1.donor_split_sum, 175);
        assert_eq!(r2.donor_split_sum, 175);
        assert_eq!(rs.donor_split_sum, 175);
        assert!(
            rs.jaccard < 0.20,
            "unpooled sibling Jaccard must not inflate to ~1.0: {}",
            rs.jaccard
        );
    }

    /// Without this, one sample with no read on the pooled junction of copy 2 had J = 1 for its
    /// other junction there and J = 0.17 in the rest of the cohort: a false event.
    #[test]
    fn a_sample_without_reads_on_a_pooled_copy_keeps_the_same_denominator() {
        let (copy1, copy2) = (key(0, 1_000, 2_000), key(0, 51_000, 52_000));
        let sibling = key(0, 51_000, 52_500);
        let explicit = BTreeMap::from([(copy1, String::from("G")), (copy2, String::from("G"))]);
        let mut cohort = vec![
            vec![
                row(copy1, 197, 190, 0, 0),
                row(copy2, 3, 0, 0, 0),
                row(sibling, 40, 0, 0, 0),
            ],
            vec![row(copy1, 200, 190, 0, 0), row(sibling, 40, 0, 0, 0)],
        ];
        let _ = group_cohort_paralogs(&mut cohort, &explicit);
        for rows in &cohort {
            assert_eq!(rows.len(), 2);
            assert!(rows.iter().all(|r| r.donor_split_sum == 240), "{rows:?}");
        }
    }

    #[test]
    fn paralog_ambig_frac_controls_pooling_threshold() {
        let (k1, k2) = (key(0, 7_934, 9_134), key(0, 107_934, 109_134));
        let explicit = BTreeMap::from([(k1, String::from("I7")), (k2, String::from("I7"))]);
        // Group ambiguity = 50 / 230 = 21.7% (k1 alone = 50 / 200 = 25%).
        let base = vec![vec![row(k1, 200, 50, 8, 6), row(k2, 30, 0, 2, 1)]; 2];
        let mut c_def = base.clone();
        assert!(group_cohort_paralogs_with_frac(&mut c_def, &explicit, 0.50).is_empty());
        assert_eq!(c_def[0].len(), 2);

        let mut c_low = base;
        let pgs = group_cohort_paralogs_with_frac(&mut c_low, &explicit, 0.20);
        assert_eq!(pgs.get(&k1).map(String::as_str), Some("PG_0001"));
        assert_eq!(c_low[0].len(), 1);
        assert_eq!(c_low[0][0].split_count, 230);
    }
}
