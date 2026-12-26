//! Joint placement of the two mates of a fragment.

use crate::aligner::VariantSplicedIndex;
use crate::aligner_denovo::rescue_mate_near_anchor;
use crate::aligner_locus::BestMateTracker;
use crate::aligner_verify::{MateAlignment, cmp_mate_quality};
use crate::config::AlignConfig;
use crate::seq::PackedRead2Bit;

/// Edits that a placement next to the mate may have more than the best one elsewhere. BWA-MEM's
/// default accepts about 3; at 12, a similar gene copy near one end of a fusion hid the fusion.
const DISCORDANT_PAIR_PENALTY: u16 = 4;

type MateRead<'a> = (&'a PackedRead2Bit, bool);
type Mates = (Option<MateAlignment>, Option<MateAlignment>);

/// Place the two mates together: rescue a missing one, let a uniquely placed mate decide between the
/// equal placements of the other, and resolve a pair that is not concordant.
pub(super) fn place_pair(
    index: &VariantSplicedIndex,
    (r1, r2): (MateRead<'_>, MateRead<'_>),
    (mut t1, mut t2): (BestMateTracker, BestMateTracker),
    cfg: &AlignConfig,
) -> Mates {
    let (a, b) = match (t1.best, t2.best) {
        (Some(a), Some(b)) => (a, b),
        (Some(a), None) => {
            let m1 = t1.finish(&index.chroms);
            return (m1, rescue_missing_mate(index, (&a, m1), r2, cfg));
        }
        (None, Some(b)) => {
            let m2 = t2.finish(&index.chroms);
            return (rescue_missing_mate(index, (&b, m2), r1, cfg), m2);
        }
        (None, None) => return (None, None),
    };
    let (n1, n2) = (t1.loci(&index.chroms), t2.loci(&index.chroms));
    if a.nh > 1 && n2 <= 1 {
        settle_by_mate(index, &mut t1, (r1, &b), cfg);
    }
    if b.nh > 1 && n1 <= 1 {
        settle_by_mate(index, &mut t2, (r2, &t1.best.unwrap_or(a)), cfg);
    }
    let (mut m1, mut m2) = (t1.finish(&index.chroms), t2.finish(&index.chroms));
    if let (Some(a), Some(b)) = (m1, m2)
        && !is_concordant_pair(&a, &b, cfg)
    {
        resolve_discordant_mates(index, (r1, r2), (&mut m1, &mut m2), &(a, b), cfg);
    }
    (m1, m2)
}

/// Look for a mate without a placement next to the other one. It was found only there, so it has as
/// many loci as its anchor, whose final form is `anchor.1`.
fn rescue_missing_mate(
    index: &VariantSplicedIndex,
    anchor: (&MateAlignment, Option<MateAlignment>),
    read: MateRead<'_>,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let mut m = rescue_mate_near_anchor(index, anchor.0, read, cfg)?;
    m.nh = m.nh.max(anchor.1.map_or(1, |a| a.nh));
    Some(m)
}

/// Choose between the placements `tr` of a read with the help of its uniquely placed `mate`; if none
/// of them is within a fragment's reach of it, look for another one there.
fn settle_by_mate(
    index: &VariantSplicedIndex,
    tr: &mut BestMateTracker,
    (read, mate): (MateRead<'_>, &MateAlignment),
    cfg: &AlignConfig,
) {
    let Some(chr) = index.chroms.get(usize::from(mate.chrom_id)) else {
        return;
    };
    if tr.decide_by_mate(chr, mate, cfg) {
        return;
    }
    if let Some(cur) = tr.best
        && let Some(m) = try_reanchor_mate(index, mate, read, &cur, cfg)
    {
        *tr = BestMateTracker::default();
        tr.best = Some(m);
    }
}

fn try_reanchor_mate(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_read: MateRead<'_>,
    cur: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    rescue_mate_near_anchor(index, anchor, mate_read, cfg)
        .filter(|m| cmp_mate_quality(m, cur).is_le() && is_concordant_pair(anchor, m, cfg))
}

fn resolve_discordant_mates(
    index: &VariantSplicedIndex,
    (r1, r2): (MateRead<'_>, MateRead<'_>),
    (m1_out, m2_out): (&mut Option<MateAlignment>, &mut Option<MateAlignment>),
    (a, b): &(MateAlignment, MateAlignment),
    cfg: &AlignConfig,
) {
    // Only a concordant placement may replace a mate that already aligns elsewhere: the rescue also
    // searches the wrong side of its anchor, where a diverged copy is no better evidence.
    let near = |anchor: &MateAlignment, read| {
        rescue_mate_near_anchor(index, anchor, read, cfg)
            .filter(|m| is_concordant_pair(anchor, m, cfg))
            .map(|m| MateAlignment {
                nh: m.nh.max(anchor.nh), // found only next to the anchor
                ..m
            })
    };
    let (r2_near_a, r1_near_b) = (near(a, r2), near(b, r1));
    let (ea, eb) = (u16::from(a.edit_distance), u16::from(b.edit_distance));
    // Both sides count both mates: the errors of the read that stays do not weigh against the pair.
    let single_cost = ea + eb + DISCORDANT_PAIR_PENALTY;
    let cost_a = r2_near_a.map_or(u16::MAX, |m| ea + u16::from(m.edit_distance));
    let cost_b = r1_near_b.map_or(u16::MAX, |m| u16::from(m.edit_distance) + eb);
    if r2_near_a.is_some() && cost_a <= cost_b && cost_a <= single_cost {
        *m2_out = r2_near_a;
    } else if r1_near_b.is_some() && cost_b < cost_a && cost_b <= single_cost {
        *m1_out = r1_near_b;
    }
}

#[inline]
pub(super) fn is_concordant_pair(a: &MateAlignment, b: &MateAlignment, cfg: &AlignConfig) -> bool {
    a.is_proper_pair_with_max(b, cfg.max_intron_len as usize)
}
