//! REF/ALT dual-allele splice-site dinucleotide motif classification for de novo junctions.
//!
//! Novel junctions whose reference motif is non-canonical (e.g. a donor created by an unseen
//! patient SNV, REF `AT` -> carrier `GT`) are admitted only as a last resort, STAR-like: one site
//! must stay canonical, anchors are long and exact, and a stricter gap penalty applies.

use crate::aligner::IndexedChrom;
use crate::aligner_denovo::DE_NOVO_INTRON_PENALTY;
use crate::splicing::SpliceStrand;

/// Stricter gap penalty for a novel REF-non-canonical junction (canonical de novo: `2..=3`).
pub(crate) const NONCANON_INTRON_PENALTY: u8 = 4;
/// Minimum exact anchor (bp) on each side of a novel REF-non-canonical junction.
pub(crate) const MIN_NONCANON_ANCHOR: usize = 12;

#[inline]
fn matches_chr_at(chr: &IndexedChrom, pos: usize, target: u8) -> bool {
    (chr.ref_seq[pos] | 0x20) == (target | 0x20) || (chr.alt_bytes()[pos] | 0x20) == (target | 0x20)
}

pub(crate) fn classify_donor_dinuc(chr: &IndexedChrom, donor: usize) -> u8 {
    if donor + 2 > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, donor, b'G')
        && (matches_chr_at(chr, donor + 1, b'T') || matches_chr_at(chr, donor + 1, b'C'));
    let rev = matches_chr_at(chr, donor, b'C') && matches_chr_at(chr, donor + 1, b'T');
    u8::from(fwd) | (u8::from(rev) << 1)
}

pub(crate) fn classify_acceptor_dinuc(chr: &IndexedChrom, acceptor: usize) -> u8 {
    if acceptor < 2 || acceptor > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, acceptor - 2, b'A') && matches_chr_at(chr, acceptor - 1, b'G');
    let rev = (matches_chr_at(chr, acceptor - 2, b'A') || matches_chr_at(chr, acceptor - 2, b'G'))
        && matches_chr_at(chr, acceptor - 1, b'C');
    u8::from(fwd) | (u8::from(rev) << 1)
}

#[inline]
pub(crate) const fn mask_to_strand(mask: u8) -> Option<SpliceStrand> {
    if (mask & 1) != 0 {
        Some(SpliceStrand::Forward)
    } else if (mask & 2) != 0 {
        Some(SpliceStrand::Reverse)
    } else {
        None
    }
}

pub(crate) fn classify_dual_allele_motif(
    chr: &IndexedChrom,
    d: usize,
    a: usize,
) -> Option<SpliceStrand> {
    mask_to_strand(classify_donor_dinuc(chr, d) & classify_acceptor_dinuc(chr, a))
}

#[inline]
fn is_strict_canonical_gt_ag(chr: &IndexedChrom, d: usize, a: usize, st: SpliceStrand) -> bool {
    let (pos, ch) = if st == SpliceStrand::Forward {
        (d + 1, b'T')
    } else {
        (a - 2, b'A')
    };
    matches_chr_at(chr, pos, ch)
}

/// De novo pair strand from both site masks; failing that, if `nc_ok` (long overhang) and one
/// site is still canonical, the junction is tagged [`SpliceStrand::NonCanonical`].
#[inline]
pub(crate) fn pair_strand(fixed: u8, other: u8, nc_ok: bool) -> Option<SpliceStrand> {
    mask_to_strand(fixed & other)
        .or_else(|| (nc_ok && (fixed | other) != 0).then_some(SpliceStrand::NonCanonical))
}

/// Gap penalty for an accepted de novo overhang of `len` bp with `ed` edits, or `None` if rejected.
/// `short_ok` gates canonical `< 12`-bp overhangs (intron length / tail quality checks).
pub(crate) fn denovo_overhang_penalty(
    chr: &IndexedChrom,
    (du, au, strand): (usize, usize, SpliceStrand),
    len: usize,
    ed: u8,
    short_ok: bool,
) -> Option<u8> {
    if strand == SpliceStrand::NonCanonical {
        return (ed == 0 && len >= MIN_NONCANON_ANCHOR).then_some(NONCANON_INTRON_PENALTY);
    }
    let ok = if len < 12 {
        ed == 0 && short_ok
    } else {
        ed <= 1
    };
    ok.then(|| {
        if ed == 0 && is_strict_canonical_gt_ag(chr, du, au, strand) {
            2
        } else {
            DE_NOVO_INTRON_PENALTY
        }
    })
}
