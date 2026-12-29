//! Paralog/repeat test for fusion junctions (#364): a split whose partner sequence nearly repeats
//! the other side's own continuation is as well explained by one locus as by two.

use crate::aligner::VariantSplicedIndex;

/// Flank length compared on each side of the junction.
const FLANK: usize = 30;
/// Matching bases (of [`FLANK`], identity `0.8`) at which the two partner loci are near-identical.
const MIN_MATCHES: usize = 24;
/// Breakpoint shift tolerance (in bp) when testing paralogous partner flanks (`-4..=4` bp).
const MAX_SHIFT: i32 = 4;

/// Junction end `(contig, breakpoint_0b, minus)`. For the 5' end `a` the segment ends at the
/// breakpoint (`+`: genomic `[.., bp)`; `-`: reverse complement of `[bp, ..)`); for the 3' end `b`
/// it starts there (`+`: `[bp, ..)`; `-`: reverse complement of `[.., bp)`).
pub type JunctionEnd = (u8, u32, bool);

/// `FLANK` oriented reference bases of `contig` read away from `bp`: `ahead` reads `[bp, bp+FLANK)`
/// forward (or, on `minus`, `[bp-FLANK, bp)` reverse-complemented, nearest base first); otherwise
/// the bases before `bp` nearest first. Off-contig bases are `N`.
fn flank(index: &VariantSplicedIndex, (c, bp, minus): JunctionEnd, ahead: bool) -> [u8; FLANK] {
    let seq = index
        .chroms
        .get(usize::from(c))
        .map_or(&[][..], |ch| ch.ref_seq.as_slice());
    let mut out = [b'N'; FLANK];
    let bp = bp as usize;
    for (k, o) in out.iter_mut().enumerate() {
        // Forward along the genome iff reading ahead on `+` or behind on `-`.
        let pos = if ahead == minus {
            bp.checked_sub(k + 1)
        } else {
            bp.checked_add(k)
        };
        let b = pos
            .and_then(|p| seq.get(p))
            .map_or(b'N', u8::to_ascii_uppercase);
        *o = if minus { complement(b) } else { b };
    }
    out
}

const fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn near_identical(x: &[u8; FLANK], y: &[u8; FLANK]) -> bool {
    let m = x.iter().zip(y).filter(|(p, q)| p == q && **p != b'N');
    m.count() >= MIN_MATCHES
}

/// `true` when the junction `a -> b` is likely a paralog/repeat artefact: `b`'s segment repeats
/// what follows `a` on `a`'s own locus, or `a`'s segment repeats what precedes `b` on `b`'s locus
/// (identity `>= 0.8` over 30 bp within `±MAX_SHIFT` bp of the junction).
#[must_use]
pub fn partner_flanks_similar(index: &VariantSplicedIndex, a: JunctionEnd, b: JunctionEnd) -> bool {
    let (a_next, a_seg) = (flank(index, a, true), flank(index, a, false));
    (-MAX_SHIFT..=MAX_SHIFT).any(|d| {
        let Some(bp) = b.1.checked_add_signed(d) else {
            return false;
        };
        let bs = (b.0, bp, b.2);
        near_identical(&a_next, &flank(index, bs, true))
            || near_identical(&a_seg, &flank(index, bs, false))
    })
}

#[cfg(test)]
mod tests {
    use super::{complement, partner_flanks_similar};
    use crate::aligner::{IndexContig, VariantSplicedIndex};

    fn seq(len: usize, mut x: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[usize::try_from(x >> 62).unwrap_or(0)]
            })
            .collect()
    }

    fn index(chroms: Vec<Vec<u8>>) -> VariantSplicedIndex {
        let contigs: Vec<IndexContig> = (chroms.into_iter().enumerate())
            .map(|(i, seq)| IndexContig {
                name: format!("chr{i}"),
                seq,
            })
            .collect();
        VariantSplicedIndex::build(&contigs, &[], &[])
    }

    #[test]
    fn repeated_partner_flank_flags_paralogs_in_either_orientation() {
        let c0 = seq(400, 0x9E37);
        // chr1 copies chr0[200..260) at 100 (paralog) and holds unrelated sequence elsewhere.
        let mut c1 = seq(400, 0x51ED);
        c1[100..160].copy_from_slice(&c0[200..260]);
        // chr2 holds the reverse complement of chr0[200..260) at 300..360.
        let mut c2 = seq(400, 0x1234);
        let rc: Vec<u8> = c0[200..260].iter().rev().map(|&b| complement(b)).collect();
        c2[300..360].copy_from_slice(&rc);
        let idx = index(vec![c0, c1, c2]);
        // chr0[..230) -> chr1[130..): chr1[130..160) repeats chr0[230..260).
        assert!(partner_flanks_similar(
            &idx,
            (0, 230, false),
            (1, 130, false)
        ));
        // Same paralog, partner on the minus strand: rc(chr2[..330)) starts with chr0[230..).
        assert!(partner_flanks_similar(
            &idx,
            (0, 230, false),
            (2, 330, true)
        ));
        // A junction into unrelated sequence is not flagged; nor is an off-contig end.
        assert!(!partner_flanks_similar(
            &idx,
            (0, 230, false),
            (1, 300, false)
        ));
        assert!(!partner_flanks_similar(
            &idx,
            (0, 230, false),
            (9, 300, false)
        ));
    }

    #[test]
    fn shifted_paralog_flanks_within_tolerance_are_rejected() {
        let c0 = seq(400, 0x9E37);
        let mut c1 = seq(400, 0x51ED);
        c1[100..160].copy_from_slice(&c0[200..260]);
        let mut c2 = seq(400, 0x1234);
        let rc: Vec<u8> = c0[200..260].iter().rev().map(|&b| complement(b)).collect();
        c2[300..360].copy_from_slice(&rc);
        let idx = index(vec![c0, c1, c2]);
        // Shifted paralog-to-self splits within -4..=4 bp (e.g. +2 bp) are caught on either strand.
        for shift in [-4_i32, -2, 2, 4] {
            let b_fwd = 130_u32.checked_add_signed(shift).expect("valid pos");
            let b_rev = 330_u32.checked_add_signed(shift).expect("valid pos");
            assert!(partner_flanks_similar(
                &idx,
                (0, 230, false),
                (1, b_fwd, false)
            ));
            assert!(partner_flanks_similar(
                &idx,
                (0, 230, false),
                (2, b_rev, true)
            ));
        }
        // Shifts outside +-4 bp are not flagged.
        assert!(!partner_flanks_similar(
            &idx,
            (0, 230, false),
            (1, 135, false)
        ));
        assert!(!partner_flanks_similar(
            &idx,
            (0, 230, false),
            (1, 125, false)
        ));
    }
}
