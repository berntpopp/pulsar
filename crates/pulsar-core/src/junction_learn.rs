//! Sample-learned novel junctions for short-overhang rescue (clean-room, from the published idea of
//! re-using junctions found in other reads: STAR two-pass, HISAT2 splice-site reuse).
//!
//! A de novo junction needs a long overhang (`>= 12` bp off-reference motifs, a 16 kb scan), so a
//! read crossing it with `5..12` bp soft-clips or aligns through into the intron. Once enough
//! fragments of the sample support a novel junction, it joins a per-chromosome `learned` table
//! that the overhang rescue scans exactly like the GTF table. Tables change only between FASTQ
//! chunks, so output is identical for every thread count; learned junctions stay "novel" for
//! every report because the GTF tables are never touched.

use rustc_hash::FxHashMap;

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::splicing::SpliceStrand;

/// `(site, partner, strand)`: `(donor, acceptor, ..)` in donor tables, `(acceptor, donor, ..)` in acceptor tables.
pub(crate) type Site = (u32, u32, SpliceStrand);

/// Distinct uniquely mapped fragments a novel junction needs before it is learned.
pub const MIN_LEARN_FRAGMENTS: u16 = 3;
/// At least one supporting fragment must anchor this many bases on both sides.
pub const MIN_LEARN_ANCHOR: u16 = 12;

/// Entries with `site` in `[lo, hi]` from the GTF table, then from the learned table (each sorted).
pub(crate) fn sites_in<'a>(
    gtf: &'a [Site],
    learned: &'a [Site],
    lo: u32,
    hi: u32,
) -> impl Iterator<Item = Site> + 'a {
    let window = move |t: &'a [Site]| {
        let i = t.partition_point(|s| s.0 < lo);
        let j = t.partition_point(|s| s.0 <= hi).max(i);
        t[i..j].iter().copied()
    };
    window(gtf).chain(window(learned))
}

type JuncKey = (u8, u32, u32, SpliceStrand);

/// Running per-junction support; `count == u16::MAX` marks an already learned junction.
#[derive(Debug, Default)]
pub struct JunctionLearner {
    support: FxHashMap<JuncKey, (u16, u16)>,
}

impl JunctionLearner {
    /// Count the novel junctions of one aligned chunk and add newly qualifying ones to `chroms`.
    /// Returns how many junctions were learned from this chunk.
    pub fn learn_chunk(
        &mut self,
        chroms: &mut [IndexedChrom],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    ) -> usize {
        let mut fresh: Vec<JuncKey> = Vec::new();
        let mut seen: Vec<JuncKey> = Vec::with_capacity(8);
        for (m1, m2) in mates {
            seen.clear();
            for m in [m1, m2].into_iter().flatten().filter(|m| m.nh == 1) {
                let Some(chr) = chroms.get(usize::from(m.chrom_id)) else {
                    continue;
                };
                for j in &m.junctions[..usize::from(m.junc_cnt)] {
                    let key = (m.chrom_id, j.donor_pos, j.acceptor_pos, j.strand);
                    if is_annotated(chr, key) || seen.contains(&key) {
                        continue;
                    }
                    seen.push(key);
                    let e = self.support.entry(key).or_insert((0, 0));
                    if e.0 == u16::MAX {
                        continue;
                    }
                    e.0 += 1;
                    e.1 = e.1.max(j.left_anchor.min(j.right_anchor));
                    if e.0 >= MIN_LEARN_FRAGMENTS && e.1 >= MIN_LEARN_ANCHOR {
                        e.0 = u16::MAX;
                        fresh.push(key);
                    }
                }
            }
        }
        insert_learned(chroms, &mut fresh);
        fresh.len()
    }
}

fn is_annotated(chr: &IndexedChrom, (_, d, a, _): JuncKey) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < d);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == d)
        .any(|s| s.1 == a)
}

fn insert_learned(chroms: &mut [IndexedChrom], fresh: &mut [JuncKey]) {
    fresh.sort_unstable();
    for &(c, d, a, s) in fresh.iter() {
        if let Some(chr) = chroms.get_mut(usize::from(c)) {
            chr.learned_donors.push((d, a, s));
            chr.learned_acceptors.push((a, d, s));
        }
    }
    let mut touched: Vec<u8> = fresh.iter().map(|k| k.0).collect();
    touched.dedup();
    for c in touched {
        if let Some(chr) = chroms.get_mut(usize::from(c)) {
            chr.learned_donors.sort_unstable();
            chr.learned_acceptors.sort_unstable();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::realign::RealignTier;
    use crate::splicing::CandidateJunction;

    fn mate(d: u32, a: u32, anchors: (u16, u16)) -> MateAlignment {
        let mut junctions = MateAlignment::empty_juncs();
        junctions[0] =
            CandidateJunction::new(d, a, anchors.0, anchors.1, SpliceStrand::NonCanonical);
        MateAlignment {
            chrom_id: 0,
            is_rc: false,
            nh: 1,
            edit_distance: 0,
            core_edits: 0,
            alt_matches: 0,
            soft_clipped: 0,
            r_start: 0,
            r_end: 0,
            indel_r_pos: 0,
            indel_delta: 0,
            tier: RealignTier::Tier0HammingVcf,
            span_cnt: 0,
            spans: MateAlignment::empty_spans(),
            junc_cnt: 1,
            junctions,
        }
    }

    fn chroms() -> Vec<IndexedChrom> {
        vec![IndexedChrom {
            annotated_donors: vec![(100, 900, SpliceStrand::Forward)],
            annotated_acceptors: vec![(900, 100, SpliceStrand::Forward)],
            ..IndexedChrom::default()
        }]
    }

    #[test]
    fn learns_only_well_supported_novel_junctions() {
        let mut idx = chroms();
        let mut l = JunctionLearner::default();
        let short = (Some(mate(300, 700, (60, 8))), None);
        let long = (Some(mate(300, 700, (60, 40))), None);
        let annotated = (Some(mate(100, 900, (60, 40))), None);
        // Both mates of one fragment count once.
        let both = (Some(mate(300, 700, (60, 8))), Some(mate(300, 700, (8, 60))));
        assert_eq!(
            l.learn_chunk(&mut idx, &[short, both, annotated, annotated]),
            0
        );
        assert_eq!(idx[0].learned_donors.len(), 0);
        assert_eq!(l.learn_chunk(&mut idx, &[long]), 1);
        assert_eq!(
            idx[0].learned_donors,
            vec![(300, 700, SpliceStrand::NonCanonical)]
        );
        assert_eq!(
            idx[0].learned_acceptors,
            vec![(700, 300, SpliceStrand::NonCanonical)]
        );
        assert_eq!(
            l.learn_chunk(&mut idx, &[long, long, long]),
            0,
            "learned once"
        );
        let gtf = &idx[0].annotated_donors;
        let got: Vec<Site> = sites_in(gtf, &idx[0].learned_donors, 90, 310).collect();
        assert_eq!(got.len(), 2);
        assert_eq!(sites_in(gtf, &idx[0].learned_donors, 101, 299).count(), 0);
    }
}
