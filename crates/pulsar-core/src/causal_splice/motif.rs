//! Splice-motif effect of a cis-variant: log2-odds change of the 9-mer 5' donor and 23-mer 3'
//! acceptor motifs, on either strand, for sequence and symbolic (SV) alleles.

use super::{CisVariantCandidate, SvType};
use crate::fmath;
use crate::splicing::SpliceStrand::{self, Reverse};

const DONOR_PWM_FLAT: [f64; 36] = [
    0.34, 0.38, 0.15, 0.13, 0.62, 0.12, 0.14, 0.12, 0.09, 0.05, 0.80, 0.06, 0.003, 0.003, 0.991,
    0.003, 0.004, 0.010, 0.004, 0.982, 0.58, 0.03, 0.36, 0.03, 0.70, 0.08, 0.12, 0.10, 0.07, 0.05,
    0.82, 0.06, 0.17, 0.15, 0.20, 0.48,
];
/// Reported log2-odds change of a motif that a deletion, insertion or inversion breaks.
pub(super) const MOTIF_LOST: f64 = -8.0;
/// `(exonic, intronic)` motif bases of the donor and of the acceptor.
const DONOR_SPAN: (u32, u32) = (3, 6);
const ACCEPTOR_SPAN: (u32, u32) = (3, 20);
/// Intronic bases between an acceptor and its polypyrimidine tract, whose columns are identical.
const TRACT_GAP: u32 = 5;

/// A splice site: the first intron base at the intron's left end, the first exon base at its right.
#[derive(Debug, Copy, Clone)]
pub(super) struct Site {
    pub pos: u32,
    pub strand: SpliceStrand,
    pub donor: bool,
}

impl Site {
    /// Whether the exon lies left of `pos` (plus-strand donor, minus-strand acceptor).
    fn exon_is_left(self) -> bool {
        self.donor != (self.strand == Reverse)
    }

    /// Genomic `[start, end)` from `skip` to `to` intronic bases plus `exonic` bases of the exon.
    fn window(self, exonic: u32, (skip, to): (u32, u32)) -> (u32, u32) {
        let left = |n: u32| self.pos.saturating_sub(n);
        let right = |n: u32| self.pos.saturating_add(n);
        match (self.exon_is_left(), skip) {
            (true, 0) => (left(exonic), right(to)),
            (true, _) => (right(skip), right(to)),
            (false, 0) => (left(to), right(exonic)),
            (false, _) => (left(to), left(skip)),
        }
    }

    fn motif_window(self) -> (u32, u32) {
        let (exonic, intronic) = [ACCEPTOR_SPAN, DONOR_SPAN][usize::from(self.donor)];
        self.window(exonic, (0, intronic))
    }

    /// HGVS-like distance of a base to the site on the transcript strand: never 0, exonic bases of a
    /// donor and intronic bases of an acceptor are negative.
    #[expect(clippy::cast_possible_wrap, reason = "coordinates < 2^31")]
    fn offset(self, base: u32) -> i32 {
        let (s, b) = (self.pos as i32, base as i32);
        if self.strand == Reverse {
            s - b - i32::from(b >= s)
        } else {
            b - s + i32::from(b >= s)
        }
    }

    /// Unsigned distance to the reference interval `[start, end)` (0 = the interval spans the site).
    #[expect(clippy::cast_possible_wrap, reason = "coordinates < 2^31")]
    pub(super) fn distance(self, (start, end): (u32, u32)) -> i32 {
        if start >= self.pos {
            (start - self.pos + 1) as i32
        } else if end > self.pos {
            0
        } else {
            (self.pos - end.max(start + 1) + 1) as i32
        }
    }
}

#[inline]
const fn orient_base(b: u8, st: SpliceStrand) -> u8 {
    match (matches!(st, Reverse), b.to_ascii_uppercase()) {
        (true, b'A') => b'T',
        (true, b'C') => b'G',
        (true, b'G') => b'C',
        (true, b'T' | b'U') => b'A',
        (true, _) => b'N',
        (false, u) => u,
    }
}

/// Reverse-complement a genomic-order sequence if the transcript is on the minus strand.
pub(super) fn to_mrna(genomic: &[u8], st: SpliceStrand) -> Vec<u8> {
    if st == Reverse {
        genomic.iter().rev().map(|&b| orient_base(b, st)).collect()
    } else {
        genomic.to_ascii_uppercase()
    }
}

#[inline]
fn motif_pos_log2(is_d: bool, m_idx: usize, ob: u8) -> f64 {
    let bi = match ob {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' | b'U' => 3,
        _ => return 0.0,
    };
    let p = if is_d {
        DONOR_PWM_FLAT[m_idx * 4 + bi]
    } else {
        match m_idx {
            0..=14 => [0.08, 0.40, 0.08, 0.44][bi],
            15 | 16 => 0.25,
            17 => [0.06, 0.65, 0.04, 0.25][bi],
            18 => [0.991, 0.003, 0.003, 0.003][bi],
            19 => [0.003, 0.003, 0.991, 0.003][bi],
            20 => [0.26, 0.14, 0.48, 0.12][bi],
            _ => [0.22, 0.23, 0.20, 0.35][bi],
        }
    };
    fmath::log2(p / 0.25)
}

/// Drop the shared suffix, then the shared prefix (VCF padding base, multi-allelic shared `REF`).
fn trim_alleles<'a>(r: &'a [u8], a: &'a [u8]) -> (usize, &'a [u8], &'a [u8]) {
    let n = r.len().min(a.len());
    let sfx = (0..n)
        .take_while(|&i| r[r.len() - 1 - i] == a[a.len() - 1 - i])
        .count();
    let (r, a) = (&r[..r.len() - sfx], &a[..a.len() - sfx]);
    let pfx = (0..n - sfx).take_while(|&i| r[i] == a[i]).count();
    (pfx, &r[pfx..], &a[pfx..])
}

/// What an allele does to the reference bases `[start, end)` (empty: a break before `start`).
pub(super) struct AlleleChange<'a> {
    pub span: (u32, u32),
    kind: ChangeKind<'a>,
}

enum ChangeKind<'a> {
    /// Same-length base changes.
    Bases(&'a [u8], &'a [u8]),
    /// Sequence indel with its trimmed `REF` and `ALT`.
    Indel(&'a [u8], &'a [u8]),
    /// The span is removed or inverted, or a sequence is joined in at a point.
    Broken,
    /// Every motif survives in one copy (tandem duplication), or the allele is not a sequence change.
    Intact,
}

/// Reference change of `c`. The `POS` base of a symbolic allele is the unchanged padding base before
/// the event (VCF 4.x), so an SV starts one base later.
#[expect(clippy::cast_possible_truncation, reason = "allele length << 4Gbp")]
pub(super) fn allele_change(c: &CisVariantCandidate) -> AlleleChange<'_> {
    let breakend = c.alt_allele.iter().any(|b| matches!(b, b'[' | b']'));
    if breakend || c.alt_allele.starts_with(b"<") {
        let after = c.pos_0b.saturating_add(1);
        let (end, kind) = match c.sv_type {
            SvType::Del | SvType::Inv => (c.end_0b, ChangeKind::Broken),
            SvType::Dup => (c.end_0b, ChangeKind::Intact),
            SvType::Ins => (after, ChangeKind::Broken),
            SvType::None if breakend => (after, ChangeKind::Broken),
            SvType::None => (after, ChangeKind::Intact),
        };
        let span = (after, end.max(after));
        return AlleleChange { span, kind };
    }
    let (pfx, r, a) = trim_alleles(&c.ref_allele, &c.alt_allele);
    let start = c.pos_0b.saturating_add(pfx as u32);
    let kind = if r.len() == a.len() {
        ChangeKind::Bases(r, a)
    } else {
        ChangeKind::Indel(r, a)
    };
    let span = (start, start.saturating_add(r.len() as u32));
    AlleleChange { span, kind }
}

impl AlleleChange<'_> {
    /// First changed base inside `[lo, hi)`; an insertion counts only between two window bases.
    fn first_in(&self, (lo, hi): (u32, u32)) -> Option<u32> {
        let (start, end) = self.span;
        let hit = if start == end {
            lo < start && start < hi
        } else {
            start < hi && end > lo
        };
        hit.then_some(start.max(lo))
    }

    /// `(offset of the first changed motif base, log2-odds change)`, or `None` outside the motif.
    pub(super) fn motif_effect(&self, site: Site) -> Option<(i32, f64)> {
        let first = self.first_in(site.motif_window())?;
        let ofs = site.offset(first);
        match self.kind {
            ChangeKind::Intact => None,
            ChangeKind::Broken => Some((ofs, MOTIF_LOST)),
            ChangeKind::Indel(r, a) => {
                Some((ofs, self.tract_indel(site, r, a).unwrap_or(MOTIF_LOST)))
            }
            ChangeKind::Bases(r, a) => self.base_changes(site, r, a),
        }
    }

    /// An indel inside the polypyrimidine tract shifts bases between identical motif columns: the
    /// change is the inserted minus the removed bases' log-odds, not the loss of the site.
    fn tract_indel(&self, site: Site, r: &[u8], a: &[u8]) -> Option<f64> {
        let (lo, hi) = site.window(0, (TRACT_GAP, ACCEPTOR_SPAN.1));
        let columns = (hi - lo) as usize;
        let inside = !site.donor && self.span.0 >= lo && self.span.1 <= hi;
        let sum = |bases: &[u8]| -> f64 {
            let it = bases.iter().take(columns);
            it.map(|&b| motif_pos_log2(false, 0, orient_base(b, site.strand)))
                .sum()
        };
        inside.then(|| sum(a) - sum(r))
    }

    fn base_changes(&self, site: Site, r: &[u8], a: &[u8]) -> Option<(i32, f64)> {
        let (lo, hi) = site.motif_window();
        let up = [ACCEPTOR_SPAN.1, DONOR_SPAN.0][usize::from(site.donor)];
        let (mut first, mut delta) = (None, 0.0);
        for (gp, (&rb, &ab)) in (self.span.0..).zip(r.iter().zip(a)) {
            if rb == ab || !(lo..hi).contains(&gp) {
                continue;
            }
            let ofs = site.offset(gp);
            // Offsets skip 0, so the columns after the site shift down by one.
            let column = ofs.saturating_add_unsigned(up) - i32::from(ofs > 0);
            let col = usize::try_from(column).ok()?;
            delta += motif_pos_log2(site.donor, col, orient_base(ab, site.strand))
                - motif_pos_log2(site.donor, col, orient_base(rb, site.strand));
            first.get_or_insert(ofs);
        }
        first.map(|ofs| (ofs, delta))
    }
}
