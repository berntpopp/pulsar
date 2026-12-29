//! Per-read allele observations at SNV candidate sites: exact 9-mer (or one-mismatch, next to
//! another candidate) probes around each site's expected read position.

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::phasing::anchor_exon_start;
use crate::splicing::SpliceStrand;

/// Read bases searched on each side of a site's expected position.
const PROBE_RADIUS: usize = 48;
/// Exons at least this long re-centre each probe by the drift the previous one found.
const DRIFT_SPAN_BP: usize = 1_000;

/// An SNV candidate site of the discovery scan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CandSite {
    pub(crate) pos: u32,
    pub(crate) chrom_id: u8,
    pub(crate) alt: u8,
    pub(crate) strand: SpliceStrand,
    /// Enough ALT reads for its coverage to ever be called; other sites only mark their
    /// neighbours as `near` and carry the drift along long exons.
    pub(crate) callable: bool,
    /// ONT 4-bp homopolymer flank (`#412`): allow `het_call` only (`gq >= 30 && af >= 0.35`).
    pub(crate) hp4_het_only: bool,
    /// Another candidate within 4 bp: its allele may sit in the flank, so one mismatch is allowed.
    near: bool,
    /// [`PROBE_RADIUS`], or less when the reference repeats an allele's 9-mer nearby.
    radius: u8,
}

impl CandSite {
    pub(crate) fn new(
        (chrom_id, pos, alt, strand): (u8, u32, u8, SpliceStrand),
        callable: bool,
    ) -> Self {
        Self {
            pos,
            chrom_id,
            alt,
            strand,
            callable,
            hp4_het_only: false,
            near: false,
            radius: u8::try_from(PROBE_RADIUS).unwrap_or(u8::MAX),
        }
    }
}

/// Set `near` and `radius` of one chromosome's position-sorted sites.
pub(crate) fn finish_cand_sites(ref_seq: &[u8], sites: &mut [CandSite]) {
    for i in 1..sites.len() {
        if sites[i].pos - sites[i - 1].pos <= 4 {
            (sites[i - 1].near, sites[i].near) = (true, true);
        }
    }
    for s in sites.iter_mut().filter(|s| s.callable) {
        s.radius = unambiguous_radius(ref_seq, s);
    }
}

/// Search radius within which a 9-mer of either allele can only be the site itself: half the
/// distance to the nearest reference copy. A read with an error at the site must not be counted
/// with the allele of such a copy.
fn unambiguous_radius(ref_seq: &[u8], s: &CandSite) -> u8 {
    let (g, full) = (
        s.pos as usize,
        u8::try_from(PROBE_RADIUS).unwrap_or(u8::MAX),
    );
    if g < 4 || g + 5 > ref_seq.len() {
        return full;
    }
    let alleles = (ref_seq[g].to_ascii_uppercase(), s.alt, usize::from(s.near));
    let flanks = Flanks::new(ref_seq, g);
    let is_copy = |c: usize| {
        c >= 4 && c + 5 <= ref_seq.len() && probe_9mer_at(ref_seq, c, &flanks, alleles).is_some()
    };
    (1..=2 * PROBE_RADIUS)
        .find(|&o| is_copy(g + o) || (g >= o && is_copy(g - o)))
        .and_then(|o| u8::try_from((o - 1) >> 1).ok())
        .map_or(full, |r| r.min(full))
}

/// Monotonic `O(|CIGAR|)` cursor mapping sorted reference positions `g` to read offsets (`#412`).
struct CigarCursor<'a> {
    cigar: &'a [u32],
    start: u32,
    idx: usize,
    q: usize,
    r: u32,
}

impl<'a> CigarCursor<'a> {
    fn new(aln: &'a LongReadAlignment) -> Self {
        Self {
            cigar: &aln.cigar,
            start: aln.start,
            idx: 0,
            q: 0,
            r: aln.start,
        }
    }

    fn read_pos(&mut self, g: u32) -> Option<usize> {
        if g < self.r {
            if g < self.start {
                return None;
            }
            (self.idx, self.q, self.r) = (0, 0, self.start);
        }
        while let Some(&w) = self.cigar.get(self.idx) {
            let len = w >> 4;
            match w & 0xF {
                CIGAR_OP_M if g < self.r + len => return Some(self.q + (g - self.r) as usize),
                CIGAR_OP_M => {
                    self.q += len as usize;
                    self.r += len;
                }
                CIGAR_OP_S | CIGAR_OP_I => self.q += len as usize,
                CIGAR_OP_D | CIGAR_OP_N if g < self.r + len => return None,
                CIGAR_OP_D | CIGAR_OP_N => self.r += len,
                _ => {}
            }
            self.idx += 1;
        }
        None
    }
}

/// Call `emit(site index, is_alt)` for every callable site of `cand_sites` (sorted by position)
/// whose allele the read shows.
pub(crate) fn probe_read_at_candidates(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (cand_sites, sj_margin): (&[CandSite], u32),
    emit: &mut dyn FnMut(usize, bool),
) {
    let (mut q_est, n_spans) = (aln.q_start as usize, aln.spans.len());
    let mut cursor = CigarCursor::new(aln);
    for (sp_idx, sp) in aln.spans.iter().enumerate() {
        let (sp_len, is_first) = (sp.q_len() as usize, sp_idx == 0);
        let Some(q_start) = anchor_exon_start(chr, seq, sp, q_est, is_first) else {
            q_est = q_est.saturating_add(sp_len);
            continue;
        };
        let (lo, hi) = (
            sp.start + if sp_idx == 0 { 4 } else { sj_margin },
            sp.end
                .saturating_sub(if sp_idx + 1 == n_spans { 4 } else { sj_margin }),
        );
        let long = sp_len >= DRIFT_SPAN_BP;
        let (mut q_drift, i0) = (
            0isize,
            cand_sites.partition_point(|s| (s.chrom_id, s.pos) < (aln.chrom_id, lo)),
        );
        for (i, s) in cand_sites.iter().enumerate().skip(i0) {
            if lo >= hi || s.chrom_id != aln.chrom_id || s.pos >= hi {
                break;
            }
            if !s.callable && !long {
                continue;
            }
            let qc = q_start + (s.pos - sp.start) as usize;
            if let Some((a, dq)) = probe_site(
                chr,
                seq,
                &mut cursor,
                (s, qc.saturating_add_signed(q_drift)),
            ) {
                q_drift += [0, dq][usize::from(long)];
                if s.callable {
                    emit(i, a);
                }
            }
        }
        q_est = q_start.saturating_add(sp_len);
    }
}

/// The allele at `s` and the drift from `q_center`. Next to a reference copy of an allele's 9-mer
/// the search is centred on the aligned base, when there is a `CIGAR`, and stops half way.
fn probe_site(
    chr: &IndexedChrom,
    seq: &[u8],
    cursor: &mut CigarCursor<'_>,
    (s, q_center): (&CandSite, usize),
) -> Option<(bool, isize)> {
    let (g, radius, mm) = (s.pos as usize, usize::from(s.radius), usize::from(s.near));
    if radius >= PROBE_RADIUS || cursor.cigar.is_empty() {
        return probe_9mer_allele(&chr.ref_seq, seq, (g, q_center), (s.alt, mm, radius));
    }
    let q = cursor.read_pos(s.pos)?;
    let (alt, dq) = probe_9mer_allele(&chr.ref_seq, seq, (g, q), (s.alt, mm, radius))?;
    Some((alt, q.cast_signed() + dq - q_center.cast_signed()))
}

/// The 4 bp on each side of a site, also packed when plain `ACGT`.
struct Flanks<'a> {
    l: &'a [u8],
    r: &'a [u8],
    fast: Option<(u32, u32)>,
}

impl<'a> Flanks<'a> {
    fn new(ref_seq: &'a [u8], g: usize) -> Self {
        let (l, r) = (&ref_seq[g - 4..g], &ref_seq[g + 1..g + 5]);
        let fast = pack_acgt4(l).zip(pack_acgt4(r));
        Self { l, r, fast }
    }
}

fn pack_acgt4(s: &[u8]) -> Option<u32> {
    let b = [s[0] & 0xDF, s[1] & 0xDF, s[2] & 0xDF, s[3] & 0xDF];
    b.iter()
        .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
        .then(|| u32::from_ne_bytes(b))
}

#[inline]
fn probe_9mer_at(
    seq: &[u8],
    q_pos: usize,
    flanks: &Flanks<'_>,
    (ref_b, alt_b, max_mm): (u8, u8, usize),
) -> Option<(usize, bool)> {
    let base = seq[q_pos].to_ascii_uppercase();
    if base != alt_b && base != ref_b {
        return None;
    }
    if let Some((lf, rf)) = flanks.fast {
        let u4 = |s: &[u8]| u32::from_ne_bytes([s[0], s[1], s[2], s[3]]) & 0xDFDF_DFDF;
        if u4(&seq[q_pos - 4..q_pos]) == lf && u4(&seq[q_pos + 1..q_pos + 5]) == rf {
            return Some((0, base == alt_b));
        }
        if max_mm == 0 {
            return None;
        }
    }
    let mm: usize = (0..4)
        .map(|i| {
            let (lb, rb) = (seq[q_pos - 4 + i], seq[q_pos + 1 + i]);
            let has_n = lb.eq_ignore_ascii_case(&b'N') || rb.eq_ignore_ascii_case(&b'N');
            usize::from(!lb.eq_ignore_ascii_case(&flanks.l[i]))
                + usize::from(!rb.eq_ignore_ascii_case(&flanks.r[i]))
                + 2 * usize::from(has_n)
        })
        .sum();
    (mm <= max_mm).then_some((mm, base == alt_b))
}

/// Nearest read position within `radius` of `q_center` showing the REF or ALT base between flanks
/// with the fewest (`<= max_mm`) mismatches: `(is_alt, offset from q_center if exact)`.
pub(crate) fn probe_9mer_allele(
    ref_seq: &[u8],
    seq: &[u8],
    (g_pos, q_center): (usize, usize),
    (alt_b, max_mm, radius): (u8, usize, usize),
) -> Option<(bool, isize)> {
    if g_pos < 4 || g_pos + 5 > ref_seq.len() || seq.len() < 9 {
        return None;
    }
    let (lo, hi) = (
        q_center.saturating_sub(radius).max(4),
        (q_center + radius).min(seq.len() - 5),
    );
    if lo > hi {
        return None;
    }
    let flanks = Flanks::new(ref_seq, g_pos);
    let alleles = (ref_seq[g_pos].to_ascii_uppercase(), alt_b, max_mm);
    let mut best: Option<((usize, usize), (bool, isize))> = None;
    let mut step = |q: usize| -> Option<(bool, isize)> {
        let (mm, is_alt) = probe_9mer_at(seq, q, &flanks, alleles)?;
        if mm == 0 {
            return Some((is_alt, q.cast_signed() - q_center.cast_signed()));
        }
        let key = (mm, q.abs_diff(q_center));
        if best.is_none_or(|(k, _)| key < k) {
            best = Some((key, (is_alt, 0)));
        }
        None
    };
    let qc = q_center.clamp(lo, hi);
    let (dl, dr) = (qc - lo, hi - qc);
    for d in 0..=dl.max(dr) {
        if d <= dl
            && let Some(h) = step(qc - d)
        {
            return Some(h);
        }
        if d > 0
            && d <= dr
            && let Some(h) = step(qc + d)
        {
            return Some(h);
        }
    }
    best.map(|(_, hit)| hit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_cigar::encode_cigar_op;

    fn linear_read_pos(aln: &LongReadAlignment, g: u32) -> Option<usize> {
        let (mut q, mut r) = (0usize, aln.start);
        for &w in &aln.cigar {
            let len = w >> 4;
            match w & 0xF {
                CIGAR_OP_M if g < r + len => return g.checked_sub(r).map(|d| q + d as usize),
                CIGAR_OP_M => (q, r) = (q + len as usize, r + len),
                CIGAR_OP_S | CIGAR_OP_I => q += len as usize,
                CIGAR_OP_D | CIGAR_OP_N => r += len,
                _ => {}
            }
        }
        None
    }

    #[test]
    fn cigar_cursor_matches_linear_scan_monotonically() {
        let aln = LongReadAlignment {
            start: 100,
            cigar: [
                (5, CIGAR_OP_S),
                (20, CIGAR_OP_M),
                (3, CIGAR_OP_I),
                (10, CIGAR_OP_M),
                (4, CIGAR_OP_D),
                (15, CIGAR_OP_M),
                (50, CIGAR_OP_N),
                (25, CIGAR_OP_M),
            ]
            .map(|(l, o)| encode_cigar_op(l, o))
            .to_vec(),
            ..Default::default()
        };
        let mut cursor = CigarCursor::new(&aln);
        for g in 95..=240 {
            assert_eq!(cursor.read_pos(g), linear_read_pos(&aln, g), "g={g}");
            // Repeated query at same position stays exact.
            assert_eq!(cursor.read_pos(g), linear_read_pos(&aln, g), "rep g={g}");
        }
    }
}
