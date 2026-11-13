//! Long-read candidate-locus chaining and selection, with index-free local re-seeding of partially
//! chained noisy reads (`ONT cDNA`, ~11% divergence).
//!
//! At ~11% per-base divergence only ~8% of read 21-mers are error-free, and the `1/7` syncmer index
//! samples a seventh of those, so a 2 kb read can carry one or two index anchors and chain only a
//! fragment of itself. Once a candidate locus is known, exact `k = 15` matches between the read and a
//! bounded genomic window around the chain (the minimap2-paper `-x splice` seed length) restore
//! anchor density without a second index.

use std::cmp::Reverse;

use rustc_hash::FxHashMap;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, tidy_locus_anchors};
use crate::aligner_long_chain::{LongAnchor, chain_locus_anchors};
use crate::aligner_long_cigar::{
    count_exact, orient_seq, poly_tail_bounds, rescue_terminal_splices,
};
use crate::seq::SYNCMER_K;

/// Minimum aligned query span (bp) of a whole-genome primary alignment.
pub(crate) const MIN_WG_ALIGNED_QUERY: u32 = 40;
/// Local seed length (exact matches merged into maximal same-diagonal runs).
const LOCAL_SEED_K: usize = 15;
const LOCAL_SEED_LEN: u8 = 15;
const _: () = assert!(LOCAL_SEED_K == LOCAL_SEED_LEN as usize);
/// Genomic flank scanned beyond a chain end that leaves read bases unaligned.
const LOCAL_FLANK_BP: u32 = 150_000;
/// Unaligned read bases (beyond poly(A/T) tails) that trigger re-seeding.
const RESEED_MIN_UNALIGNED: u32 = 60;
const KMER_MASK: u32 = (1u32 << 30) - 1; // 2 bits x LOCAL_SEED_K
/// A read k-mer hitting more window positions than this is a local repeat (Alu, paralog) and dropped.
const MAX_WINDOW_OCC: u8 = 2;
/// Max diagonal / read distance at which another local run corroborates a run shorter than 20 bp.
const SUPPORT_DIAG: i64 = 32;
const SUPPORT_READ: u32 = 200;
/// Ambiguous (repeated in the read) k-mer marker.
const AMBIGUOUS: u32 = u32::MAX;
/// Read bases compared beyond a short window-seed anchor, and the matches that extend it.
const VWIN_EXT: usize = 12;
const VWIN_EXT_MIN: usize = 10;

/// Chain `anchors` on `chrom_id` into a scored candidate (chain score + aligned-span bonus).
pub(crate) fn chain_candidate(
    index: &VariantSplicedIndex,
    oriented: &[u8],
    anchors: &[LongAnchor],
    (chrom_id, is_rc): (u8, bool),
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    let chr = index.chroms.get(usize::from(chrom_id))?;
    let anchors = verify_window_anchors(&chr.ref_seq, oriented, anchors);
    let (spans, junctions, (q_start, q_end), score) =
        chain_locus_anchors(chr, oriented, &anchors, cfg)?;
    let mut c = LongReadAlignment::default();
    (c.chrom_id, c.is_rc, c.q_start, c.q_end) = (chrom_id, is_rc, q_start, q_end.max(q_start));
    (c.start, c.end) = (
        spans.first().map_or(0, |s| s.start),
        spans.last().map_or(0, |s| s.end),
    );
    (c.chain_score, c.dp_score, c.spans, c.junctions) = (score, score, spans, junctions);
    if !index.is_whole_genome() {
        rescue_terminal_splices(chr, oriented, &mut c);
    }
    c.chain_score += i32::try_from(c.q_end.saturating_sub(c.q_start) >> 4).unwrap_or(0);
    Some(c)
}

/// Window-seed anchors are exact only over their exon-segment overlap (`len < 21`): extend each along
/// its diagonal where the read keeps matching (`>= VWIN_EXT_MIN` of `VWIN_EXT` bases per side), and
/// drop one still shorter than a majority seed, i.e. a 1-10 bp spill onto an exon the read does not
/// continue into.
fn verify_window_anchors(ref_seq: &[u8], read: &[u8], anchors: &[LongAnchor]) -> Vec<LongAnchor> {
    let fits = |r: usize, g: usize| {
        read.get(r..r + VWIN_EXT)
            .zip(ref_seq.get(g..g + VWIN_EXT))
            .is_some_and(|(x, y)| count_exact(x, y) >= VWIN_EXT_MIN)
    };
    let ext = u32::try_from(VWIN_EXT).unwrap_or(0);
    let verify = |a: LongAnchor| {
        let (r, g, len) = (a.r_pos as usize, a.g_pos as usize, usize::from(a.len));
        let right = fits(r + len, g + len);
        let left = r >= VWIN_EXT && g >= VWIN_EXT && fits(r - VWIN_EXT, g - VWIN_EXT);
        let total = len + VWIN_EXT * (usize::from(left) + usize::from(right));
        (total * 2 > SYNCMER_K).then(|| LongAnchor {
            r_pos: a.r_pos - ext * u32::from(left),
            g_pos: a.g_pos - ext * u32::from(left),
            len: u8::try_from(total.min(SYNCMER_K)).unwrap_or(a.len),
            ..a
        })
    };
    anchors
        .iter()
        .filter_map(|&a| {
            if a.is_vwin && usize::from(a.len) < SYNCMER_K {
                verify(a)
            } else {
                Some(a)
            }
        })
        .collect()
}

/// Highest chain score (first wins ties) and the runner-up score (`0` floor) for `MAPQ`.
pub(crate) fn pick_best_candidate(
    cands: Vec<(LongReadAlignment, Vec<LongAnchor>)>,
) -> (Option<LongReadAlignment>, i32) {
    let (mut best, mut second) = (None::<LongReadAlignment>, 0i32);
    for (c, _) in cands {
        if best.as_ref().is_none_or(|b| c.chain_score > b.chain_score) {
            second = best.as_ref().map_or(second, |b| b.chain_score);
            best = Some(c);
        } else {
            second = second.max(c.chain_score);
        }
    }
    (best, second)
}

/// Re-chain the best candidate if it leaves `>= RESEED_MIN_UNALIGNED` read bases (outside poly(A/T)
/// tails) unaligned, adding local `k = 15` anchors; keep a re-chain only if it aligns more of the
/// read. Denser local anchors inflate a chain score, so a runner-up is re-seeded only when the leader
/// is weak (aligns under a third of the read): then every candidate is re-seeded and compared alike.
pub(crate) fn reseed_partial_candidates(
    index: &VariantSplicedIndex,
    seq: &[u8],
    cands: &mut [(LongReadAlignment, Vec<LongAnchor>)],
    cfg: &AlignConfig,
) {
    let Some(lead) = (0..cands.len()).min_by_key(|&i| (Reverse(cands[i].0.chain_score), i)) else {
        return;
    };
    let (r0, re) = poly_tail_bounds(seq);
    let lead_span = cands[lead].0.q_end.saturating_sub(cands[lead].0.q_start) as usize;
    let weak = lead_span * 3 < re.saturating_sub(r0);
    for i in (0..cands.len()).filter(|&i| weak || i == lead) {
        if let Some(n) = reseed_candidate(index, seq, &cands[i], cfg) {
            cands[i].0 = n;
        }
    }
}

fn reseed_candidate(
    index: &VariantSplicedIndex,
    seq: &[u8],
    (c, anchors): &(LongReadAlignment, Vec<LongAnchor>),
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    let oriented = orient_seq(seq, c.is_rc);
    let chr = index.chroms.get(usize::from(c.chrom_id))?;
    let window = reseed_window(c, &oriented, chr.ref_seq.len())?;
    let local = local_window_anchors(&chr.ref_seq, &oriented, window);
    if local.is_empty() {
        return None;
    }
    let mut merged = [anchors.as_slice(), &local].concat();
    tidy_locus_anchors(&mut merged);
    chain_candidate(index, &oriented, &merged, (c.chrom_id, c.is_rc), cfg)
        .filter(|n| n.q_end - n.q_start > c.q_end - c.q_start)
}

fn reseed_window(c: &LongReadAlignment, oriented: &[u8], chr_len: usize) -> Option<(u32, u32)> {
    let (r0, re) = poly_tail_bounds(oriented);
    let (r0, re) = (u32::try_from(r0).ok()?, u32::try_from(re).ok()?);
    let head = c.q_start.saturating_sub(r0) >= RESEED_MIN_UNALIGNED;
    let tail = re.saturating_sub(c.q_end) >= RESEED_MIN_UNALIGNED;
    if !head && !tail {
        return None;
    }
    let chr_len = u32::try_from(chr_len).unwrap_or(u32::MAX);
    let lo = if head {
        c.start.saturating_sub(LOCAL_FLANK_BP)
    } else {
        c.start
    };
    let hi = if tail {
        c.end.saturating_add(LOCAL_FLANK_BP)
    } else {
        c.end
    };
    Some((lo, hi.min(chr_len)))
}

#[inline]
const fn base2(b: u8) -> Option<u32> {
    match b | 0x20 {
        b'a' => Some(0),
        b'c' => Some(1),
        b'g' => Some(2),
        b't' | b'u' => Some(3),
        _ => None,
    }
}

/// Call `f(pos, kmer)` for every `LOCAL_SEED_K`-mer of `seq` free of non-`ACGT` bases.
fn for_each_kmer(seq: &[u8], mut f: impl FnMut(usize, u32)) {
    let (mut k, mut run) = (0u32, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        match base2(b) {
            Some(v) => {
                k = ((k << 2) | v) & KMER_MASK;
                run += 1;
            }
            None => run = 0,
        }
        if run >= LOCAL_SEED_K {
            f(i + 1 - LOCAL_SEED_K, k);
        }
    }
}

/// Exact `k = 15` matches of `read` (already oriented to the forward genome strand) inside
/// `ref_seq[g_lo..g_hi]`, merged into maximal same-diagonal runs and returned as chain anchors.
///
/// k-mers occurring more than once in the read (poly(A), simple repeats) are skipped. Returns no
/// anchors when the window is so repetitive that hits exceed `4 x read length`.
pub(crate) fn local_window_anchors(
    ref_seq: &[u8],
    read: &[u8],
    (g_lo, g_hi): (u32, u32),
) -> Vec<LongAnchor> {
    let mut table: FxHashMap<u32, u32> = FxHashMap::default();
    for_each_kmer(read, |r, k| {
        let r = u32::try_from(r).unwrap_or(AMBIGUOUS);
        table.entry(k).and_modify(|v| *v = AMBIGUOUS).or_insert(r);
    });
    let (lo, hi) = (g_lo as usize, (g_hi as usize).min(ref_seq.len()));
    if table.is_empty() || lo >= hi {
        return Vec::new();
    }
    let cap = read.len() * 4;
    let mut hits: Vec<(i64, u32, u32)> = Vec::new();
    for_each_kmer(&ref_seq[lo..hi], |g_off, k| {
        if hits.len() <= cap
            && let Some(&r) = table.get(&k).filter(|&&r| r != AMBIGUOUS)
            && let Ok(g) = u32::try_from(lo + g_off)
        {
            hits.push((i64::from(g) - i64::from(r), r, g));
        }
    });
    if hits.len() > cap {
        return Vec::new();
    }
    drop_window_repeats(&mut hits, read.len());
    let runs = merge_diagonal_runs(&mut hits);
    let mut out = keep_supported_runs(&runs);
    out.sort_unstable();
    out
}

fn drop_window_repeats(hits: &mut Vec<(i64, u32, u32)>, read_len: usize) {
    let mut occ = vec![0u8; read_len];
    for &(_, r, _) in hits.iter() {
        if let Some(c) = occ.get_mut(r as usize) {
            *c = c.saturating_add(1);
        }
    }
    hits.retain(|&(_, r, _)| occ.get(r as usize).is_some_and(|&c| c <= MAX_WINDOW_OCC));
}

/// Keep runs of `>= 20 bp`, and shorter runs only when another run lies on a nearby diagonal close
/// in the read: an isolated 15-mer hit 100 kb away must not open a spurious intron.
fn keep_supported_runs(runs: &[(i64, LongAnchor)]) -> Vec<LongAnchor> {
    let near = |i: usize, j: usize| {
        let (a, b) = (runs[i], runs[j]);
        a.1.r_pos.abs_diff(b.1.r_pos) <= SUPPORT_READ
    };
    let mut out = Vec::with_capacity(runs.len());
    for i in 0..runs.len() {
        let in_band =
            |&j: &usize| j != i && runs[j].0.abs_diff(runs[i].0) <= SUPPORT_DIAG.unsigned_abs();
        let supported = runs[i].1.len >= 20
            || (i.saturating_sub(64)..(i + 64).min(runs.len()))
                .filter(in_band)
                .any(|j| near(i, j));
        if supported {
            out.push(runs[i].1);
        }
    }
    out
}

/// Merge consecutive same-diagonal k-mer hits into `(diagonal, run anchor)`, sorted by diagonal.
fn merge_diagonal_runs(hits: &mut [(i64, u32, u32)]) -> Vec<(i64, LongAnchor)> {
    hits.sort_unstable();
    let mut out: Vec<(i64, LongAnchor)> = Vec::new();
    let mut prev: Option<(i64, u32)> = None;
    for &(diag, r, g) in hits.iter() {
        let extends = prev == Some((diag, r.wrapping_sub(1)));
        prev = Some((diag, r));
        if let Some((_, last)) = out.last_mut().filter(|_| extends)
            && last.len < u8::MAX
        {
            last.len += 1;
            continue;
        }
        let anchor = LongAnchor {
            r_pos: r,
            g_pos: g,
            is_vwin: false,
            len: LOCAL_SEED_LEN,
        };
        out.push((diag, anchor));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo_genome(n: usize) -> Vec<u8> {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                match x & 3 {
                    0 => b'A',
                    1 => b'C',
                    2 => b'G',
                    _ => b'T',
                }
            })
            .collect()
    }

    #[test]
    fn noisy_read_recovers_dense_anchors_across_an_intron() {
        let g = pseudo_genome(20_000);
        // Spliced read: exon1 = g[2000..2400], exon2 = g[9000..9400]; a substitution every 20 bp
        // leaves no error-free 21-mer for a k = 21 seed, but plenty of 15-mers.
        let mut read: Vec<u8> = [&g[2000..2400], &g[9000..9400]].concat();
        for i in (5..read.len()).step_by(20) {
            read[i] = if read[i] == b'A' { b'C' } else { b'A' };
        }
        let anchors = local_window_anchors(&g, &read, (0, 20_000));
        assert!(anchors.iter().all(|a| usize::from(a.len) >= LOCAL_SEED_K));
        let on_exon = |a: &&LongAnchor, r0: u32, g0: u32| {
            a.r_pos >= r0
                && a.r_pos < r0 + 400
                && i64::from(a.g_pos) - i64::from(a.r_pos) == i64::from(g0) - i64::from(r0)
        };
        assert!(anchors.iter().filter(|a| on_exon(a, 0, 2000)).count() >= 15);
        assert!(anchors.iter().filter(|a| on_exon(a, 400, 9000)).count() >= 15);
        let noise = anchors.len()
            - anchors
                .iter()
                .filter(|a| on_exon(a, 0, 2000) || on_exon(a, 400, 9000))
                .count();
        assert!(noise <= 2, "{noise} off-diagonal anchors");
    }

    #[test]
    fn repeated_read_kmers_and_windows_outside_reference_yield_nothing() {
        let poly_a = vec![b'A'; 200];
        let g = [pseudo_genome(1_000), vec![b'A'; 500]].concat();
        assert_eq!(local_window_anchors(&g, &poly_a, (0, 1_500)), Vec::new());
        assert_eq!(
            local_window_anchors(&g, &g[100..300], (5_000, 6_000)),
            Vec::new()
        );
        let exact = local_window_anchors(&g, &g[100..300], (0, 1_000));
        assert_eq!((exact.len(), exact[0].r_pos, exact[0].g_pos), (1, 0, 100));
        assert_eq!(usize::from(exact[0].len), 200);
    }

    #[test]
    fn short_window_anchor_is_kept_only_where_the_read_continues() {
        let g = pseudo_genome(4_000);
        // Spliced read: exon 1000..1050, then exon 3000..3050 from read position 50.
        let read = [&g[1_000..1_050], &g[3_000..3_050]].concat();
        let a = |r_pos, g_pos, len| LongAnchor {
            r_pos,
            g_pos,
            is_vwin: true,
            len,
        };
        let out = verify_window_anchors(
            &g,
            &read,
            &[a(35, 1_035, 15), a(50, 3_000, 2), a(50, 2_000, 2)],
        );
        // The donor-side 15-bp seed extends upstream; a 2-bp spill the read continues into becomes a
        // 14-bp anchor; a 2-bp chance spill onto another exon is dropped.
        assert_eq!(out, [a(23, 1_023, 21), a(50, 3_000, 14)]);
    }
}
