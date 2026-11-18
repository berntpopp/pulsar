//! Genotyping of long-read candidate SNV sites: the reads covering each site, its het or hom-alt
//! call, and the per-read observations of the het sites that phasing links.
use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::phasing::{
    DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass, probe_read_at_candidates,
};
use crate::phasing_mec::try_build_hom_alt_variant;
use crate::splicing::SpliceStrand;
use crate::stats::compute_het_gq;
use rayon::prelude::*;

/// Each read's candidate-site observations, `site << 1 | is_alt`, in probe order, packed by
/// [`push_obs`] (#369: a B7 `HiFi` sample has 1.98e9 of them, 16 GB as `u64`; mostly 1 B packed).
fn probe_reads(
    index: &VariantSplicedIndex,
    oriented_reads: &[std::borrow::Cow<'_, [u8]>],
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[(u8, u32, u8, SpliceStrand)],
    sj_margin: u32,
) -> Vec<Vec<u8>> {
    oriented_reads
        .par_iter()
        .zip(alignments.par_iter())
        .map(|(seq, aln_opt)| {
            let (mut obs, mut prev) = (Vec::new(), 0);
            if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15)
                && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
            {
                probe_read_at_candidates(chr, seq, aln, (cand_sites, sj_margin), &mut |s, alt| {
                    push_obs(&mut obs, &mut prev, (s as u64) << 1 | u64::from(alt));
                });
            }
            obs.shrink_to_fit(); // every read's buffer is held until genotyping ends
            obs
        })
        .collect()
}

/// Append observation `o` (`site << 1 | is_alt`) as a LEB128 varint of the zigzag site delta to
/// the previous one, shifted left by one, plus the alt bit. A read's next observation is
/// usually the next candidate site, so most take one byte.
#[expect(
    clippy::cast_possible_truncation,
    reason = "LEB128: each byte keeps only the low 7 bits"
)]
fn push_obs(buf: &mut Vec<u8>, prev: &mut u64, o: u64) {
    let d = (o >> 1).wrapping_sub(*prev);
    *prev = o >> 1;
    let z = (d << 1) ^ 0u64.wrapping_sub(d >> 63);
    // ponytail: the alt-bit shift drops zigzag bit 63, so |site delta| must be < 2^62 (site
    // indices index a candidate Vec, far below that); widen to u128 if that ever changes.
    debug_assert!(z >> 63 == 0, "site delta {d} too large to pack");
    let mut v = z << 1 | (o & 1);
    while v >= 0x80 {
        buf.push((v & 0x7f) as u8 | 0x80);
        v >>= 7;
    }
    buf.push(v as u8);
}

/// The observations of one [`push_obs`]-packed buffer, in push order; stops at a truncated or
/// over-long (> 10 byte) varint instead of panicking.
fn decode_obs(buf: &[u8]) -> impl Iterator<Item = u64> + '_ {
    let (mut bytes, mut prev) = (buf.iter(), 0u64);
    std::iter::from_fn(move || {
        let (mut v, mut shift) = (0u64, 0);
        loop {
            if shift >= 64 {
                return None;
            }
            let b = *bytes.next()?;
            v |= u64::from(b & 0x7f) << shift;
            shift += 7;
            if b < 0x80 {
                break;
            }
        }
        let z = v >> 1;
        prev = prev.wrapping_add((z >> 1) ^ 0u64.wrapping_sub(z & 1));
        Some(prev << 1 | (v & 1))
    })
}

pub(crate) fn genotype_and_collect_observations(
    index: &VariantSplicedIndex,
    oriented_reads: &[std::borrow::Cow<'_, [u8]>],
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[(u8, u32, u8, SpliceStrand)],
    cfg: &PhasingConfig,
) -> (Vec<DiscoveredRnaVariant>, ReadVarObs) {
    let per_read = probe_reads(index, oriented_reads, alignments, cand_sites, cfg.sj_margin);
    let counts = site_counts(&per_read, cand_sites.len());
    // A site's call depends only on its own counts: judged in parallel, kept in site order.
    let judged: Vec<Option<(DiscoveredRnaVariant, bool)>> = (0..cand_sites.len())
        .into_par_iter()
        .map(|s| genotype_site(index, cand_sites[s], counts[s], cfg))
        .collect();
    let (mut variants, mut het_idx) = (Vec::new(), vec![usize::MAX; cand_sites.len()]);
    for (s, (v, het)) in judged
        .into_iter()
        .enumerate()
        .filter_map(|(s, j)| Some((s, j?)))
    {
        if het {
            het_idx[s] = variants.len();
        }
        variants.push(v);
    }
    (variants, het_read_obs(per_read, &het_idx))
}

/// `[depth, alt count]` per site, saturating at `u32::MAX`: summed over 32 read blocks in
/// parallel (per-observation atomic adds on shared counters cost ~1,200 CPU-s on ONT cDNA).
fn site_counts(per_read: &[Vec<u8>], n_sites: usize) -> Vec<[u32; 2]> {
    let add = |mut a: Vec<[u32; 2]>, b: Vec<[u32; 2]>| {
        for (x, y) in a.iter_mut().zip(&b) {
            *x = [x[0].saturating_add(y[0]), x[1].saturating_add(y[1])];
        }
        a
    };
    (per_read.par_chunks(per_read.len().div_ceil(32).max(1)))
        .map(|reads| {
            let mut c = vec![[0u32; 2]; n_sites];
            for o in reads.iter().flat_map(|r| decode_obs(r)) {
                let e = &mut c[(o >> 1) as usize];
                *e = [
                    e[0].saturating_add(1),
                    e[1].saturating_add(u32::from(o & 1 == 1)),
                ];
            }
            c
        })
        .reduce(|| vec![[0u32; 2]; n_sites], add)
}

/// Each read's `(variant, is_alt)` at het sites (`het_idx[site]`, `usize::MAX` if none), in the
/// order a walk over the sites, each over its reads in read order, pushes them: a stable sort
/// of the read's het-site observations by site.
fn het_read_obs(per_read: Vec<Vec<u8>>, het_idx: &[usize]) -> ReadVarObs {
    per_read
        .into_par_iter()
        .map(|packed| {
            let het = |o: u64| Some(het_idx[(o >> 1) as usize]).filter(|&v| v != usize::MAX);
            let mut obs: Vec<u64> = decode_obs(&packed).filter(|&o| het(o).is_some()).collect();
            obs.sort_by_key(|o| o >> 1);
            obs.into_iter()
                .filter_map(|o| Some((het(o)?, o & 1 == 1)))
                .collect()
        })
        .collect()
}

/// The site's het call (`true`: its reads are tagged) or hom-alt call (`false`), if any.
fn genotype_site(
    index: &VariantSplicedIndex,
    (chrom_id, pos_0b, alt_base, strand): (u8, u32, u8, SpliceStrand),
    [depth, alt_count]: [u32; 2],
    cfg: &PhasingConfig,
) -> Option<(DiscoveredRnaVariant, bool)> {
    let ref_count = depth.saturating_sub(alt_count);
    let af = f64::from(alt_count) / f64::from(depth.max(1));
    let gq = compute_het_gq(ref_count, alt_count);
    let min_af = cfg.min_af.max(if depth >= 12 { 0.30 } else { 0.0 });
    let ref_base = index.chroms[chrom_id as usize].ref_seq[pos_0b as usize].to_ascii_uppercase();
    let site = (chrom_id, pos_0b, ref_base, alt_base);
    if depth >= cfg.min_depth
        && alt_count >= cfg.min_alt_count
        && (min_af..=cfg.max_af).contains(&af)
        && gq >= 14
    {
        let v = DiscoveredRnaVariant {
            chrom_id,
            pos_0b,
            ref_base,
            alt_base,
            ref_count,
            alt_count,
            depth,
            af,
            gq,
            strand,
            class: VariantClass::GermlineHet,
            phase_set_1b: None,
            alt_on_hap1: false,
            linkage_r2: 0.0,
        };
        return Some((v, true));
    }
    try_build_hom_alt_variant(index, site, (ref_count, alt_count), strand).map(|v| (v, false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn het_read_obs_matches_a_per_site_walk() {
        let mut rng = ChaCha8Rng::seed_from_u64(37);
        let n_sites = 40;
        let per_read: Vec<Vec<u64>> = (0..300)
            .map(|_| {
                let n = rng.gen_range(0..12);
                (0..n)
                    .map(|_| rng.gen_range(0..n_sites) << 1 | rng.gen_range(0..2))
                    .collect()
            })
            .collect();
        let het_idx: Vec<usize> = (0..n_sites)
            .map(|s| {
                if rng.gen_bool(0.4) {
                    usize::try_from(s).unwrap_or(usize::MAX)
                } else {
                    usize::MAX
                }
            })
            .collect();
        // The v0.21 order: transpose to sites, then push each het site's reads in read order.
        let mut want: ReadVarObs = vec![Vec::new(); per_read.len()];
        for (s, &v) in het_idx.iter().enumerate().filter(|e| *e.1 != usize::MAX) {
            for (r, obs) in per_read.iter().enumerate() {
                for &o in obs.iter().filter(|&&o| (o >> 1) as usize == s) {
                    want[r].push((v, o & 1 == 1));
                }
            }
        }
        let packed: Vec<Vec<u8>> = per_read.iter().map(|r| pack(r)).collect();
        assert_eq!(het_read_obs(packed, &het_idx), want);
    }

    fn pack(obs: &[u64]) -> Vec<u8> {
        let (mut buf, mut prev) = (Vec::new(), 0);
        for &o in obs {
            push_obs(&mut buf, &mut prev, o);
        }
        buf
    }

    #[test]
    fn packed_observations_round_trip_in_push_order() {
        let mut rng = ChaCha8Rng::seed_from_u64(369);
        let big = 1u64 << 40;
        for _ in 0..200 {
            let n = rng.gen_range(0..50);
            // ascending runs, repeats, backward jumps and huge indices
            let obs: Vec<u64> = (0..n)
                .map(|_| {
                    let hi = [64, big][usize::from(rng.gen_bool(0.1))];
                    rng.gen_range(0..hi) << 1 | rng.gen_range(0..2)
                })
                .collect();
            assert_eq!(decode_obs(&pack(&obs)).collect::<Vec<_>>(), obs);
        }
        let run: Vec<u64> = (1_000..1_500).map(|s| s << 1 | (s & 1)).collect();
        // site +1 steps after the first: one byte per observation
        assert_eq!(pack(&run).len(), 2 + 499);
        assert_eq!(
            site_counts(&[pack(&[4, 5, 5]), pack(&[5])], 3),
            vec![[0, 0], [0, 0], [4, 3]]
        );
        // a corrupt over-long varint (11 continuation bytes) ends the stream, no shift overflow
        let mut bad = pack(&[6]);
        bad.extend([0x80; 11]);
        assert_eq!(decode_obs(&bad).collect::<Vec<_>>(), vec![6]);
    }
}
