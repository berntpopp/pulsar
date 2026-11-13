//! Secondary dense `k = 15` closed-syncmer seed table over annotated exons for high-error long reads.
//!
//! At ~10% per-base divergence (`ONT` `RNA002` direct RNA, `ONT` cDNA) only ~11% of read 21-mers are
//! error-free and the primary index keeps `1/7` of 21-mer positions, so the true locus of a short or
//! very noisy read can carry zero or one seed. `15`-mers are error-free about twice as often, and a
//! closed syncmer (Edgar 2021, `PeerJ` 9:e10805: a `k`-mer whose smallest `s`-mer is its first or last)
//! is selected from its own bases alone, so every error-free genomic syncmer is also sampled on the
//! read, unlike a `(w,k)`-minimizer, which needs its whole window intact. `k = 15`, `s = 10` gives a
//! density of `2 / (k - s + 1) = 1/3`, matching the seed length and density of the minimap2 `-x splice`
//! preset (Li 2018, *Bioinformatics* 34:3094). Only the union of GTF exons (~157 Mbp for GENCODE v46)
//! is indexed: ~52 M entries, ~0.5 GB, built in seconds at alignment time, never stored in `.pidx`.

use rayon::prelude::*;

use crate::aligner::{IndexTranscript, VariantSplicedIndex};
use crate::aligner_long::OrientedSeedHit;
use crate::aligner_long_chain::LongAnchor;

/// Seed (`k`-mer) length.
pub(crate) const DENSE_K: usize = 15;
const DENSE_LEN: u8 = 15;
const _: () = assert!(DENSE_LEN as usize == DENSE_K);
const DENSE_S: usize = 10;
/// Constituent `s`-mers per `k`-mer.
const S_PER_K: usize = DENSE_K - DENSE_S + 1;
const K_BITS: u32 = 30;
const _: () = assert!(K_BITS as usize == 2 * DENSE_K);
const K_MASK: u64 = (1u64 << K_BITS) - 1;
const S_MASK: u64 = (1u64 << (2 * DENSE_S)) - 1;
/// A `k`-mer with more exonic copies than this (paralog families, repeats in UTRs) is skipped.
const MAX_DENSE_OCC: usize = 32;
const MAX_BUCKET_BITS: u32 = 24;

/// Sorted `(hash << 33 | genome-strand << 32 | flat genomic coordinate)` entries with a bucket table
/// over the top hash bits.
#[derive(Debug, Default)]
pub struct LongSeedIndex {
    entries: Vec<u64>,
    offsets: Vec<u32>,
    bucket_bits: u32,
}

impl LongSeedIndex {
    /// Index every closed syncmer inside the merged GTF exons of `index`'s reference.
    #[must_use]
    pub fn build(index: &VariantSplicedIndex, txs: &[IndexTranscript]) -> Self {
        let exons = merged_exons(index.chroms.len(), txs);
        let mut entries: Vec<u64> = index
            .chroms
            .par_iter()
            .zip(exons.par_iter())
            .flat_map_iter(|(chr, ex)| {
                let mut v = Vec::new();
                for &(s, e) in ex {
                    let (s, e) = (s as usize, (e as usize).min(chr.ref_seq.len()));
                    let Some(seq) = chr.ref_seq.get(s..e) else {
                        continue;
                    };
                    for_each_closed_syncmer(seq, |p, h, st| {
                        if let Ok(off) = u32::try_from(s + p) {
                            let flat = u64::from(chr.flat_offset.saturating_add(off));
                            v.push((h << 33) | (u64::from(st) << 32) | flat);
                        }
                    });
                }
                v
            })
            .collect();
        entries.par_sort_unstable();
        let bucket_bits = entries
            .len()
            .max(256)
            .ilog2()
            .min(MAX_BUCKET_BITS)
            .min(K_BITS);
        let mut offsets = vec![0u32; (1usize << bucket_bits) + 1];
        for &e in &entries {
            offsets[bucket_of(e >> 33, bucket_bits) + 1] += 1;
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        Self {
            entries,
            offsets,
            bucket_bits,
        }
    }

    /// Number of indexed seed positions.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.entries.len()
    }

    /// `true` when no exon carried a seed (no GTF, or exons shorter than `k`).
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Heap footprint in bytes.
    #[must_use]
    pub const fn heap_bytes(&self) -> usize {
        self.entries.len() * 8 + self.offsets.len() * 4
    }

    fn lookup(&self, h: u64) -> &[u64] {
        let b = bucket_of(h, self.bucket_bits);
        let (Some(&lo), Some(&hi)) = (self.offsets.get(b), self.offsets.get(b + 1)) else {
            return &[];
        };
        let bucket = self.entries.get(lo as usize..hi as usize).unwrap_or(&[]);
        let first = bucket.partition_point(|&e| e >> 33 < h);
        let n = bucket[first..]
            .iter()
            .take_while(|&&e| e >> 33 == h)
            .count();
        &bucket[first..first + n]
    }

    /// Anchors of `seq` (forward read orientation) against the exon table, oriented like the primary
    /// index hits (`r_pos` on the reverse-complemented read for `is_rc` hits).
    pub(crate) fn collect_hits(
        &self,
        index: &VariantSplicedIndex,
        seq: &[u8],
        out: &mut Vec<OrientedSeedHit>,
    ) {
        let max_r = u32::try_from(seq.len().saturating_sub(DENSE_K)).unwrap_or(0);
        for_each_closed_syncmer(seq, |p, h, read_st| {
            let hits = self.lookup(h);
            if hits.len() > MAX_DENSE_OCC {
                return;
            }
            let r = u32::try_from(p).unwrap_or(0);
            for &e in hits {
                let is_rc = ((e >> 32) & 1 == 1) != read_st;
                let flat = u32::try_from(e & 0xFFFF_FFFF).unwrap_or(u32::MAX);
                if let Some((chrom_id, g_pos)) = index.resolve_genomic_coord(flat) {
                    let r_pos = if is_rc { max_r.saturating_sub(r) } else { r };
                    let anchor = LongAnchor {
                        r_pos,
                        g_pos,
                        is_vwin: false,
                        len: DENSE_LEN,
                    };
                    out.push(OrientedSeedHit {
                        chrom_id,
                        is_rc,
                        anchor,
                    });
                }
            }
        });
    }
}

fn bucket_of(h: u64, bits: u32) -> usize {
    usize::try_from(h >> (K_BITS - bits)).unwrap_or(usize::MAX)
}

/// Thomas Wang's invertible 64-bit integer hash restricted to `mask` (a bijection on `0..=mask`), as
/// used for `k`-mer ordering in Li 2018.
const fn inv_hash(mut x: u64, mask: u64) -> u64 {
    x = (!x).wrapping_add(x << 21) & mask;
    x ^= x >> 24;
    x = x.wrapping_add(x << 3).wrapping_add(x << 8) & mask;
    x ^= x >> 14;
    x = x.wrapping_add(x << 2).wrapping_add(x << 4) & mask;
    x ^= x >> 28;
    x.wrapping_add(x << 31) & mask
}

const fn base2(b: u8) -> Option<u64> {
    match b | 0x20 {
        b'a' => Some(0),
        b'c' => Some(1),
        b'g' => Some(2),
        b't' | b'u' => Some(3),
        _ => None,
    }
}

/// Call `f(pos, hash, is_rev)` for each canonical closed syncmer of `seq` free of non-`ACGT` bases:
/// `hash` is the hashed canonical `k`-mer, `is_rev` whether the reverse complement is canonical.
/// `s`-mers are ordered by their hashed canonical value, so selection is strand-symmetric.
fn for_each_closed_syncmer(seq: &[u8], mut f: impl FnMut(usize, u64, bool)) {
    let (mut kf, mut kr, mut sf, mut sr, mut run) = (0u64, 0u64, 0u64, 0u64, 0usize);
    let mut ring = [0u64; 8];
    for (i, &b) in seq.iter().enumerate() {
        let Some(v) = base2(b) else {
            run = 0;
            continue;
        };
        kf = ((kf << 2) | v) & K_MASK;
        kr = (kr >> 2) | ((3 - v) << (K_BITS - 2));
        sf = ((sf << 2) | v) & S_MASK;
        sr = (sr >> 2) | ((3 - v) << (2 * DENSE_S - 2));
        run += 1;
        if run >= DENSE_S {
            ring[(i + 1 - DENSE_S) & 7] = inv_hash(sf.min(sr), S_MASK);
        }
        if run >= DENSE_K {
            let p = i + 1 - DENSE_K;
            let m = (0..S_PER_K).map(|u| ring[(p + u) & 7]).min().unwrap_or(0);
            if ring[p & 7] == m || ring[(p + S_PER_K - 1) & 7] == m {
                f(p, inv_hash(kf.min(kr), K_MASK), kr < kf);
            }
        }
    }
}

fn merged_exons(n_chroms: usize, txs: &[IndexTranscript]) -> Vec<Vec<(u32, u32)>> {
    let mut by_chr: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
    for tx in txs {
        if let Some(v) = by_chr.get_mut(usize::from(tx.chrom_id)) {
            v.extend(tx.exons.iter().copied().filter(|&(s, e)| s < e));
        }
    }
    for v in &mut by_chr {
        v.sort_unstable();
        let mut out: Vec<(u32, u32)> = Vec::with_capacity(v.len());
        for &(s, e) in v.iter() {
            match out.last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => out.push((s, e)),
            }
        }
        *v = out;
    }
    by_chr
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    fn pseudo(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    }

    fn syncmers(s: &[u8]) -> Vec<(usize, u64, bool)> {
        let mut v = Vec::new();
        for_each_closed_syncmer(s, |p, h, r| v.push((p, h, r)));
        v
    }

    #[test]
    fn closed_syncmers_are_strand_symmetric_and_about_one_third_dense() {
        let s = pseudo(30_000, 0x9E37_79B9_7F4A_7C15);
        let fwd = syncmers(&s);
        let n_kmers = s.len() - DENSE_K + 1;
        assert!(fwd.len() * 100 > n_kmers * 29 && fwd.len() * 100 < n_kmers * 38);
        let mut rev: Vec<(usize, u64, bool)> = syncmers(&rc(&s))
            .into_iter()
            .map(|(p, h, r)| (s.len() - DENSE_K - p, h, !r))
            .collect();
        rev.sort_unstable();
        assert_eq!(fwd, rev);
    }

    #[test]
    fn inv_hash_is_a_bijection_on_small_masks() {
        let mask = (1u64 << 12) - 1;
        let mut seen: Vec<u64> = (0..=mask).map(|x| inv_hash(x, mask)).collect();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), 1 << 12);
    }

    #[test]
    fn merged_exons_unions_overlaps_per_chromosome() {
        let tx = |chrom_id, exons: Vec<(u32, u32)>| IndexTranscript {
            chrom_id,
            strand: crate::splicing::SpliceStrand::Forward,
            exons,
        };
        let m = merged_exons(
            2,
            &[
                tx(0, vec![(10, 20), (40, 50)]),
                tx(0, vec![(15, 30)]),
                tx(1, vec![(5, 6)]),
                tx(7, vec![(1, 2)]),
            ],
        );
        assert_eq!(m, vec![vec![(10, 30), (40, 50)], vec![(5, 6)]]);
    }

    #[test]
    fn window_seed_anchors_only_the_bases_on_each_exon_segment() {
        use crate::aligner::{
            IndexContig, IndexTranscript, VariantSplicedIndex, pack_virtual_coord,
        };
        use crate::aligner_long::append_record_anchors;
        let g: Vec<u8> = (0..4_000u32)
            .map(|i| b"ACGT"[((i * 7 + (i >> 2)) & 3) as usize])
            .collect();
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: crate::splicing::SpliceStrand::Forward,
            exons: vec![(1_000, 1_300), (3_000, 3_300)],
        };
        let contig = IndexContig {
            name: "c".into(),
            seq: g,
        };
        let index = VariantSplicedIndex::build(&[contig], &[], &[tx]);
        let Some(seg1) = index.virtual_windows[0].segments.get(1) else {
            panic!("window has two exon segments");
        };
        let anchors = |spill: u16| {
            let fc = pack_virtual_coord(0, seg1.tpl_offset + spill - 21).unwrap_or(0);
            let mut out = Vec::new();
            append_record_anchors(&index, fc, false, (500, 2_000), &mut out);
            out.iter()
                .map(|h| (h.anchor.r_pos, h.anchor.g_pos, h.anchor.len))
                .collect::<Vec<_>>()
        };
        // A 2-bp spill past the donor is an exact match of 19 + 2 bases, not 21 on either exon.
        assert_eq!(anchors(2), [(500, 1_281, 19), (519, 3_000, 2)]);
        // A 10/11 split anchors each side with its own exact-match length.
        assert_eq!(anchors(10), [(500, 1_289, 11), (511, 3_000, 10)]);
    }
}
