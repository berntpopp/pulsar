//! Joint placement of the two mates of a fragment.

use crate::aligner::VariantSplicedIndex;
use crate::aligner_denovo::rescue_mate_near_anchor;
use crate::aligner_verify::{MateAlignment, cmp_mate_quality};
use crate::config::AlignConfig;
use crate::seq::PackedRead2Bit;

const DISCORDANT_PAIR_PENALTY: u16 = 12;

pub(super) fn try_reanchor_mate(
    index: &VariantSplicedIndex,
    anchor: &MateAlignment,
    mate_read: (&PackedRead2Bit, bool),
    cur: &MateAlignment,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    (cur.nh > 1 && anchor.nh == 1)
        .then(|| rescue_mate_near_anchor(index, anchor, mate_read, cfg))
        .flatten()
        .filter(|m| cmp_mate_quality(m, cur).is_le() && is_concordant_pair(anchor, m, cfg))
}

pub(super) fn resolve_discordant_mates(
    index: &VariantSplicedIndex,
    (r1, r2): ((&PackedRead2Bit, bool), (&PackedRead2Bit, bool)),
    (m1_out, m2_out): (&mut Option<MateAlignment>, &mut Option<MateAlignment>),
    (a, b): &(MateAlignment, MateAlignment),
    cfg: &AlignConfig,
) {
    // Only a concordant placement may replace a mate that already aligns elsewhere: the rescue also
    // searches the wrong side of its anchor, where a diverged copy is no better evidence.
    let near = |anchor: &MateAlignment, read| {
        rescue_mate_near_anchor(index, anchor, read, cfg)
            .filter(|m| is_concordant_pair(anchor, m, cfg))
    };
    let (r2_near_a, r1_near_b) = (near(a, r2), near(b, r1));
    let (ea, eb) = (u16::from(a.edit_distance), u16::from(b.edit_distance));
    let single_cost = ea.min(eb) + DISCORDANT_PAIR_PENALTY;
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
