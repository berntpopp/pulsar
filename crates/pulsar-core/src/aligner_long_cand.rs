//! Long-read candidate-locus chaining and selection, with index-free local re-seeding of partially
//! chained noisy reads (`ONT cDNA`, ~11% divergence).
//!
//! At ~11% per-base divergence only ~8% of read 21-mers are error-free, and the `1/7` syncmer index
//! samples a seventh of those, so a 2 kb read can carry one or two index anchors and chain only a
//! fragment of itself. Once a candidate locus is known, exact `k = 15` matches between the read and a
//! bounded genomic window around the chain (the minimap2-paper `-x splice` seed length) restore
//! anchor density without a second index.

use std::cmp::Reverse;

use rustc_hash::{FxBuildHasher, FxHashMap};

use crate::aligner::VariantSplicedIndex;
use crate::aligner_exec::AlignConfig;
use crate::aligner_long::{LongReadAlignment, OrientedSeedHit, tidy_locus_anchors};
use crate::aligner_long_chain::{LongAnchor, chain_locus_anchors};
use crate::aligner_long_cigar::{orient_seq, poly_tail_bounds};
use crate::aligner_long_rescue::rescue_terminal_splices;
use crate::aligner_long_seed::BASE2_LUT;

const LOCUS_BIN_SHIFT: u32 = 14; // 16,384 bp exon-cluster density bin

type LocusBinKey = (u8, bool, u32);
type LocusBinVal = (u32, u32, u32, u32);

/// Up to 6 candidate loci `(chrom, is_rc, lo, hi)`: 16 kb density bins ranked by read-distinct seed
/// votes (transcript-window seeds count twice), padded by half the max intron.
pub(crate) fn top_candidate_loci(
    hits: &[OrientedSeedHit],
    max_intron_len: u32,
) -> Vec<(u8, bool, u32, u32)> {
    extend_candidate_loci(Vec::new(), hits, max_intron_len)
}

/// Append to `out` up to 6 [`top_candidate_loci`] of `hits` whose unpadded extent no window of `out`
/// already contains (a 16 kb bin shift of a known locus is not a new locus).
pub(crate) fn extend_candidate_loci(
    mut out: Vec<(u8, bool, u32, u32)>,
    hits: &[OrientedSeedHit],
    max_intron_len: u32,
) -> Vec<(u8, bool, u32, u32)> {
    let mut bins: FxHashMap<LocusBinKey, LocusBinVal> = FxHashMap::default();
    for h in hits {
        let (g, r_bin) = (h.anchor.g_pos, (h.anchor.r_pos >> 3).max(1));
        let b0 = g >> LOCUS_BIN_SHIFT;
        for b in [b0.saturating_sub(1), b0] {
            let e = bins.entry((h.chrom_id, h.is_rc, b)).or_insert((0, g, g, 0));
            (e.1, e.2) = (e.1.min(g), e.2.max(g));
            if e.3 != r_bin {
                (e.0, e.3) = (e.0 + if h.anchor.is_vwin { 2 } else { 1 }, r_bin);
            }
        }
    }
    let mut ranked: Vec<(LocusBinKey, LocusBinVal)> = bins.into_iter().collect();
    ranked.sort_unstable_by_key(|&((cid, is_rc, b), (votes, min_g, _, _))| {
        (Reverse(votes), cid, is_rc, min_g, b)
    });
    let pad = max_intron_len >> 1;
    let cap = out.len() + 6;
    for ((cid, is_rc, _), (_, min_g, max_g, _)) in ranked {
        let (lo, hi) = (min_g.saturating_sub(pad), max_g.saturating_add(pad));
        if !out
            .iter()
            .any(|&(c, r, l, h)| c == cid && r == is_rc && min_g >= l && max_g <= h)
        {
            out.push((cid, is_rc, lo, hi));
            if out.len() >= cap {
                break;
            }
        }
    }
    out
}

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

/// Chain `anchors` on `chrom_id` into a scored candidate (chain score + aligned-span bonus).
pub(crate) fn chain_candidate(
    index: &VariantSplicedIndex,
    oriented: &[u8],
    anchors: &[LongAnchor],
    (chrom_id, is_rc, precise): (u8, bool, bool),
    cfg: &AlignConfig,
) -> Option<LongReadAlignment> {
    let chr = index.chroms.get(usize::from(chrom_id))?;
    let (spans, junctions, (q_start, q_end), score) =
        chain_locus_anchors(chr, oriented, anchors, cfg, precise)?;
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

/// Re-chain the winning candidate with the banded splice-aware split and middle-exon search, which
/// the ranking pass skips; its chain score (and so `MAPQ`) stays that of the ranking pass.
pub(crate) fn rechain_precise(
    index: &VariantSplicedIndex,
    seq: &[u8],
    (c, anchors): (LongReadAlignment, Vec<LongAnchor>),
    cfg: &AlignConfig,
) -> LongReadAlignment {
    let oriented = orient_seq(seq, c.is_rc);
    match chain_candidate(index, &oriented, &anchors, (c.chrom_id, c.is_rc, true), cfg) {
        Some(p) => LongReadAlignment {
            chain_score: c.chain_score,
            ..p
        },
        None => c,
    }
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
            cands[i] = n;
        }
    }
}

fn reseed_candidate(
    index: &VariantSplicedIndex,
    seq: &[u8],
    (c, anchors): &(LongReadAlignment, Vec<LongAnchor>),
    cfg: &AlignConfig,
) -> Option<(LongReadAlignment, Vec<LongAnchor>)> {
    let oriented = orient_seq(seq, c.is_rc);
    let chr = index.chroms.get(usize::from(c.chrom_id))?;
    let window = reseed_window(c, &oriented, chr.ref_seq.len())?;
    let local = local_window_anchors(&chr.ref_seq, &oriented, window);
    if local.is_empty() {
        return None;
    }
    let mut merged = [anchors.as_slice(), &local].concat();
    tidy_locus_anchors(&mut merged);
    chain_candidate(index, &oriented, &merged, (c.chrom_id, c.is_rc, false), cfg)
        .filter(|n| n.q_end - n.q_start > c.q_end - c.q_start)
        .map(|n| (n, merged))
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

/// 15-bit L1-resident Bloom index (4 KiB = `[u64; 512]`, 32,768 bits) for local 15-mer filtering.
const LOCAL_BLOOM_WORDS: usize = 512;

#[inline]
const fn bloom_bit(k: u32) -> usize {
    (k.wrapping_mul(0x9E37_79B9) >> 17) as usize
}

/// Call `f(pos, kmer)` for every `LOCAL_SEED_K`-mer of `seq` free of non-`ACGT` bases.
fn for_each_kmer(seq: &[u8], mut f: impl FnMut(usize, u32)) {
    let (mut k, mut run) = (0u32, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        let v = BASE2_LUT[usize::from(b)];
        if v < 4 {
            k = ((k << 2) | u32::from(v)) & KMER_MASK;
            run += 1;
            if run >= LOCAL_SEED_K {
                f(i + 1 - LOCAL_SEED_K, k);
            }
        } else {
            run = 0;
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
    window: (u32, u32),
) -> Vec<LongAnchor> {
    local_runs(ref_seq, read, window, true)
}

/// [`local_window_anchors`] without the support filter: every maximal exact run, for callers
/// that validate candidates by alignment.
pub(crate) fn local_window_runs(
    ref_seq: &[u8],
    read: &[u8],
    window: (u32, u32),
) -> Vec<LongAnchor> {
    local_runs(ref_seq, read, window, false)
}

/// Unique read 15-mers of a [`local_runs`] scan.
struct ReadKmers {
    bloom: [u64; LOCAL_BLOOM_WORDS],
    /// 15-mer -> read position ([`AMBIGUOUS`]: repeated in the read).
    table: FxHashMap<u32, u32>,
    /// Hits beyond this count mark the window as too repetitive.
    cap: usize,
}

/// Append every unique read k-mer hit `(diagonal, r, g)` of `window` (at genome position `lo`) in
/// genome order; `None` when the hits exceed `cap`.
fn scan_window_kmer_hits(
    window: &[u8],
    lo: usize,
    read: &ReadKmers,
    hits: &mut Vec<(i64, u32, u32)>,
) -> Option<()> {
    let (mut k, mut run) = (0u32, 0usize);
    for (i, &b) in window.iter().enumerate() {
        let v = BASE2_LUT[usize::from(b)];
        if v >= 4 {
            run = 0;
            continue;
        }
        k = ((k << 2) | u32::from(v)) & KMER_MASK;
        run += 1;
        if run < LOCAL_SEED_K {
            continue;
        }
        let bit = bloom_bit(k);
        if ((read.bloom[bit >> 6] >> (bit & 63)) & 1) == 0 {
            continue;
        }
        if let Some(&r) = read.table.get(&k)
            && r != AMBIGUOUS
            && let Ok(g) = u32::try_from(lo + i + 1 - LOCAL_SEED_K)
        {
            if hits.len() == read.cap {
                return None;
            }
            hits.push((i64::from(g) - i64::from(r), r, g));
        }
    }
    Some(())
}

/// Windows at least this long use the aligned 8-mer prefilter.
const PREFILTER_MIN_WINDOW: usize = 4_096;
/// Reads with more distinct 15-mers than this fill the 65,536-bit 8-mer set too much to filter.
const PREFILTER_MAX_KMERS: usize = 16_384;

/// 2-bit code (`BASE2_LUT` order, first base most significant) of 8 `ACGTU` bases of either case;
/// other bytes give an arbitrary code (the exact scan behind the filter rejects them).
#[inline]
fn code8(b: [u8; 8]) -> usize {
    let raw = (u64::from_be_bytes(b) >> 1) & 0x0303_0303_0303_0303;
    let mut x = raw ^ ((raw >> 1) & 0x0101_0101_0101_0101);
    x = (x | (x >> 6)) & 0x000F_000F_000F_000F;
    x = (x | (x >> 12)) & 0x0000_00FF_0000_00FF;
    ((x | (x >> 24)) & 0xFFFF) as usize
}

/// [`scan_window_kmer_hits`] visiting only candidate 15-mers: a 15-mer contains exactly one
/// 8-aligned 8-mer of the window, so a block whose 8-mer is in no unique read 15-mer rules out all
/// 8 of its 15-mers. Same hits, same order, same `cap` rule.
fn scan_window_prefiltered(
    window: &[u8],
    lo: usize,
    read: &ReadKmers,
    hits: &mut Vec<(i64, u32, u32)>,
) -> Option<()> {
    let mut set8 = vec![0u64; 1_024];
    for (&k, _) in read.table.iter().filter(|&(_, &r)| r != AMBIGUOUS) {
        for i in 0..8 {
            let c = ((k >> (2 * i)) & 0xFFFF) as usize;
            set8[c >> 6] |= 1u64 << (c & 63);
        }
    }
    let (blocks, _) = window.as_chunks::<8>();
    for (bi, &b) in blocks.iter().enumerate() {
        let c = code8(b);
        if (set8[c >> 6] >> (c & 63)) & 1 == 1 {
            let from = (bi * 8).saturating_sub(7);
            let to = (bi * 8 + LOCAL_SEED_K).min(window.len());
            scan_window_kmer_hits(&window[from..to], lo + from, read, hits)?;
        }
    }
    Some(())
}

fn local_runs(
    ref_seq: &[u8],
    read: &[u8],
    (g_lo, g_hi): (u32, u32),
    supported_only: bool,
) -> Vec<LongAnchor> {
    let mut table: FxHashMap<u32, u32> =
        FxHashMap::with_capacity_and_hasher(read.len(), FxBuildHasher);
    for_each_kmer(read, |r, k| {
        let r = u32::try_from(r).unwrap_or(AMBIGUOUS);
        table.entry(k).and_modify(|v| *v = AMBIGUOUS).or_insert(r);
    });
    let (lo, hi) = (g_lo as usize, (g_hi as usize).min(ref_seq.len()));
    if table.is_empty() || lo >= hi {
        return Vec::new();
    }
    let mut bloom = [0u64; LOCAL_BLOOM_WORDS];
    let mut has_unique = false;
    for (&k, &r) in &table {
        if r != AMBIGUOUS {
            let bit = bloom_bit(k);
            bloom[bit >> 6] |= 1u64 << (bit & 63);
            has_unique = true;
        }
    }
    if !has_unique {
        return Vec::new();
    }
    let scan = if hi - lo >= PREFILTER_MIN_WINDOW && table.len() <= PREFILTER_MAX_KMERS {
        scan_window_prefiltered
    } else {
        scan_window_kmer_hits
    };
    let kmers = ReadKmers {
        bloom,
        table,
        cap: read.len() * 4,
    };
    let mut hits = Vec::new();
    if scan(&ref_seq[lo..hi], lo, &kmers, &mut hits).is_none() {
        return Vec::new();
    }
    drop_window_repeats(&mut hits, read.len());
    let runs = merge_diagonal_runs(&mut hits);
    let mut out = if supported_only {
        keep_supported_runs(&runs)
    } else {
        runs.into_iter().map(|r| r.1).collect()
    };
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

    fn hit(g_pos: u32) -> OrientedSeedHit {
        let anchor = LongAnchor {
            r_pos: g_pos % 1_000,
            g_pos,
            is_vwin: false,
            len: 21,
        };
        OrientedSeedHit {
            chrom_id: 0,
            is_rc: false,
            anchor,
        }
    }

    /// Re-review #3: a locus already proposed (padded window around `15_000..18_000`) is not re-added
    /// when its seeds reach 1 kb further, past a 16 kb bin boundary (unpadded extent inside the
    /// window); a padded-window containment test re-added it and tied the locus with itself.
    #[test]
    fn extend_candidate_loci_skips_a_bin_shifted_known_locus() {
        let known = vec![(0u8, false, 15_000 - 1_000, 18_000 + 1_000)];
        let hits: Vec<OrientedSeedHit> = (15_200..18_800).step_by(100).map(hit).collect();
        assert_eq!(extend_candidate_loci(known.clone(), &hits, 2_000), known);
        let far: Vec<OrientedSeedHit> = (40_000..41_000).step_by(100).map(hit).collect();
        assert_eq!(extend_candidate_loci(known.clone(), &far, 2_000).len(), 2);
    }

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

    /// P3: the 8-mer prefilter must find exactly the hits of the plain scan, with `N` runs, lowercase
    /// and `U` bases, at every window offset and end alignment, and for hits at both window ends.
    #[test]
    fn prefiltered_scan_matches_plain_scan() {
        let mut g = pseudo_genome(20_011);
        for i in (0..g.len()).step_by(977) {
            g[i] = b"Nu-"[i % 3];
        }
        g[5_000..6_000].make_ascii_lowercase();
        for off in 0..40usize {
            let l = 4_096 + 397 * off;
            let w = &g[off..off + l];
            let read = [&w[..300], &w[1_001..1_400], &w[2_900..3_100], &w[l - 60..]].concat();
            let mut table: FxHashMap<u32, u32> = FxHashMap::default();
            let mut bloom = [0u64; LOCAL_BLOOM_WORDS];
            for_each_kmer(&read, |r, k| {
                table.insert(k, u32::try_from(r).unwrap_or(AMBIGUOUS));
                let bit = bloom_bit(k);
                bloom[bit >> 6] |= 1u64 << (bit & 63);
            });
            let kmers = ReadKmers {
                bloom,
                table,
                cap: 1 << 20,
            };
            let (mut plain, mut fast) = (Vec::new(), Vec::new());
            let _ = scan_window_kmer_hits(w, off, &kmers, &mut plain);
            let _ = scan_window_prefiltered(w, off, &kmers, &mut fast);
            assert!(plain.len() > 800, "{} hits", plain.len());
            assert_eq!(plain, fast, "offset {off}");
        }
        for b in b"ACGTUacgtu" {
            let lut = usize::from(BASE2_LUT[usize::from(*b)]);
            assert_eq!(code8([*b; 8]), lut * 0x5555);
        }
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
    fn local_runs_bloom_handles_exact_cap_overflow_all_n_and_case_u() {
        // Unique 15-mer repeated exactly `cap = read.len() * 4` times vs `cap + 1` times.
        let read = b"ACGTACGTACGTTGA".to_vec(); // 15 bp -> cap = 60
        let cap = read.len() * 4;
        let sep = b"N";
        let at_cap: Vec<u8> = (0..cap).flat_map(|_| [&read[..], sep].concat()).collect();
        let over_cap: Vec<u8> = (0..=cap).flat_map(|_| [&read[..], sep].concat()).collect();
        // `at_cap` passes the cap check (though `drop_window_repeats` drops > MAX_WINDOW_OCC);
        // verify `scan_window_kmer_hits` directly at exact `cap` vs `cap + 1`.
        let mut table: FxHashMap<u32, u32> = FxHashMap::default();
        let mut bloom = [0u64; LOCAL_BLOOM_WORDS];
        for_each_kmer(&read, |r, k| {
            table.insert(k, u32::try_from(r).unwrap_or(AMBIGUOUS));
            let bit = bloom_bit(k);
            bloom[bit >> 6] |= 1u64 << (bit & 63);
        });
        let kmers = ReadKmers { bloom, table, cap };
        for scan in [scan_window_kmer_hits, scan_window_prefiltered] {
            let mut hits = Vec::new();
            assert_eq!(scan(&at_cap, 0, &kmers, &mut hits), Some(()));
            assert_eq!(hits.len(), cap);
            assert_eq!(scan(&over_cap, 0, &kmers, &mut Vec::new()), None);
        }
        // All-N window yields nothing; lowercase + U read matches uppercase T genome.
        let g = pseudo_genome(500);
        assert_eq!(
            local_window_runs(&vec![b'N'; 500], &g[50..120], (0, 500)),
            Vec::new()
        );
        let rna: Vec<u8> = g[50..120]
            .iter()
            .map(|&b| {
                if b == b'T' {
                    b'u'
                } else {
                    b.to_ascii_lowercase()
                }
            })
            .collect();
        let got = local_window_runs(&g, &rna, (0, 500));
        assert_eq!(got, local_window_runs(&g, &g[50..120], (0, 500)));
        assert_eq!(
            (got.len(), got[0].g_pos, usize::from(got[0].len)),
            (1, 50, 70)
        );
    }
}
