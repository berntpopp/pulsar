//! Genotyping of long-read candidate SNV sites: the reads covering each site, its het or hom-alt
//! call, and the per-read observations of the het sites that phasing links.
use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::fmath;
use crate::phasing::{DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass};
use crate::phasing_alleles::{AlleleSite, AlleleTally, tally_alleles};
use crate::phasing_mec::try_build_hom_alt_variant;
use crate::phasing_model::HomModel;
use crate::phasing_probe::{CandSite, probe_read_at_candidates};
use crate::phasing_rivals::RivalCounts;
use crate::seq_flat::ReadSeqs;
use crate::stats::{compute_het_gq, fisher_exact_two_sided_2x2};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

/// Flat varint-packed candidate observations across all reads (`#378`): one contiguous buffer +
/// `offsets` instead of millions of per-read heap `Vec<u8>` allocations.
struct FlatReadObs {
    data: Vec<u8>,
    offsets: Vec<u64>,
}

impl FlatReadObs {
    #[inline]
    fn slice(&self, r_idx: usize) -> &[u8] {
        let s = usize::try_from(self.offsets[r_idx]).unwrap_or(0);
        let e = usize::try_from(self.offsets[r_idx + 1]).unwrap_or(s);
        &self.data[s..e]
    }
}

/// Each read's candidate-site observations, `site << 1 | is_alt`, in probe order, packed into a
/// flat buffer in parallel read chunks (`#369`, `#378`).
fn probe_reads<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[CandSite],
    sj_margin: u32,
) -> FlatReadObs {
    const CHUNK: usize = 8_192;
    let n = alignments.len();
    let chunks: Vec<(Vec<u8>, Vec<u32>)> = (0..n.div_ceil(CHUNK))
        .into_par_iter()
        .map(|ci| {
            let (lo, hi) = (ci * CHUNK, ((ci + 1) * CHUNK).min(n));
            let (mut data, mut lens, mut seq_buf) = (
                Vec::with_capacity((hi - lo) * 8),
                Vec::with_capacity(hi - lo),
                Vec::new(),
            );
            for (r_idx, aln_opt) in alignments.iter().enumerate().take(hi).skip(lo) {
                let start = data.len();
                if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15)
                    && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
                {
                    let mut prev = 0u64;
                    reads.with_oriented_seq(r_idx, aln.is_rc, &mut seq_buf, |seq| {
                        probe_read_at_candidates(
                            chr,
                            seq,
                            aln,
                            (cand_sites, sj_margin),
                            &mut |s, alt| {
                                push_obs(&mut data, &mut prev, (s as u64) << 1 | u64::from(alt));
                            },
                        );
                    });
                }
                lens.push(u32::try_from(data.len() - start).unwrap_or(u32::MAX));
            }
            (data, lens)
        })
        .collect();
    let total_bytes: usize = chunks.iter().map(|(d, _)| d.len()).sum();
    let mut data = Vec::with_capacity(total_bytes);
    let mut offsets = Vec::with_capacity(n + 1);
    offsets.push(0u64);
    for (d, lens) in chunks {
        data.extend_from_slice(&d);
        for len in lens {
            let next = offsets.last().copied().unwrap_or(0) + u64::from(len);
            offsets.push(next);
        }
    }
    FlatReadObs { data, offsets }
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

pub(crate) fn genotype_and_collect_observations<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    (cand_sites, reads_by_chrom): (&[CandSite], &[Vec<u32>]),
    cfg: &PhasingConfig,
) -> (Vec<DiscoveredRnaVariant>, ReadVarObs) {
    let per_read = probe_reads(index, reads, alignments, cand_sites, cfg.sj_margin);
    let counts = site_counts_by_chrom(&per_read, cand_sites, reads_by_chrom);
    // A site's het call depends only on its own counts: judged in parallel, kept in site order.
    let hets: Vec<Option<DiscoveredRnaVariant>> = (0..cand_sites.len())
        .into_par_iter()
        .map(|s| het_call(index, cand_sites[s], counts[s], cfg))
        .collect();
    let model = HomModel::snv(cfg);
    let hom_sites: Vec<usize> = (0..cand_sites.len())
        .filter(|&s| hets[s].is_none() && model.supports(counts[s][0] - counts[s][1], counts[s][1]))
        .collect();
    let tallies = tally_hom_sites(
        index,
        (reads, alignments),
        reads_by_chrom,
        (cand_sites, &hom_sites),
    );
    let mut tallies = hom_sites.iter().zip(tallies).peekable();
    let (mut variants, mut het_idx) = (Vec::new(), vec![usize::MAX; cand_sites.len()]);
    let mut extra_obs: Vec<(usize, Vec<u32>, Vec<u32>)> = Vec::new();
    for (s, het) in hets.iter().enumerate() {
        if let Some(v) = het {
            het_idx[s] = variants.len();
            variants.push(v.clone());
        } else if let Some((_, tally)) = tallies.next_if(|t| *t.0 == s) {
            let phase_gq =
                tally
                    .as_ref()
                    .and_then(|(_, _, sr)| sr.as_ref())
                    .and_then(|(ar, sr)| {
                        phase_confirmed_slip_gq(
                            cand_sites[s],
                            (ar, sr),
                            (&per_read, cand_sites, &hets),
                        )
                    });
            let slip_reads =
                phase_gq.and_then(|_| tally.as_ref().and_then(|(_, _, sr)| sr.clone()));
            let base_tally = tally.map(|(t, r, _)| (t, r));
            let called = call_without_ref_reads(
                index,
                cand_sites[s],
                (counts[s], base_tally, phase_gq),
                (model, cfg),
            );
            let start_idx = variants.len();
            variants.extend(called);
            if phase_gq.is_some()
                && let Some((ar, sr)) = slip_reads
                && variants.len() == start_idx + 1
                && variants[start_idx].class == VariantClass::GermlineHet
                && variants[start_idx].alt_base == cand_sites[s].alt
            {
                extra_obs.push((start_idx, ar, sr));
            }
        }
    }
    let mut read_obs = het_read_obs(&per_read, &het_idx);
    merge_extra_het_obs(&mut read_obs, extra_obs);
    (variants, read_obs)
}

type HomSiteTally = Option<(AlleleTally, RivalCounts, Option<(Vec<u32>, Vec<u32>)>)>;

/// The alleles of all reads over the sites `hom_sites` (indices into `cand_sites`), in that order;
/// `None` where no alignment has a `CIGAR`.
fn tally_hom_sites<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    (reads, alignments): (&R, &[Option<LongReadAlignment>]),
    reads_by_chrom: &[Vec<u32>],
    (cand_sites, hom_sites): (&[CandSite], &[usize]),
) -> Vec<HomSiteTally> {
    let mut out = Vec::with_capacity(hom_sites.len());
    for on_chrom in hom_sites.chunk_by(|&a, &b| cand_sites[a].chrom_id == cand_sites[b].chrom_id) {
        let cid = usize::from(cand_sites[on_chrom[0]].chrom_id);
        let ref_seq = &index.chroms[cid].ref_seq;
        // Every callable site has its 9-mer inside the contig.
        let sites: Vec<AlleleSite> = (on_chrom.iter())
            .filter_map(|&s| {
                let (g, alt) = (cand_sites[s].pos, cand_sites[s].alt);
                AlleleSite::snv(ref_seq, g, (ref_seq[g as usize].to_ascii_uppercase(), alt))
            })
            .collect();
        let r_list = &reads_by_chrom[cid];
        let has_cigar = |&r: &u32| {
            alignments[r as usize]
                .as_ref()
                .is_some_and(|a| !a.cigar.is_empty())
        };
        if sites.len() == on_chrom.len() && r_list.iter().any(has_cigar) {
            let tallies = tally_alleles(
                &index.chroms[cid],
                (reads, alignments, r_list),
                &sites,
                false,
            );
            out.extend(tallies.into_iter().zip(&sites).map(|(mut tally, site)| {
                let (rivals, slip_reads) = tally.take_rivals_with_reads(site);
                Some((tally, rivals, slip_reads))
            }));
        } else {
            out.extend(on_chrom.iter().map(|_| None));
        }
    }
    out
}

/// Phase-aware confirmation of an ONT het SNV opposite a homopolymer deletion (`#412`): if `alt`
/// reads and `slip` reads co-segregate (`r^2 >= 0.65`, Fisher `p <= 0.01`, `>= 3` reads per
/// haplotype) with a neighboring het SNV on the same reads, returns its Phred linkage quality.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clamped to 14..=99"
)]
fn phase_confirmed_slip_gq(
    site: CandSite,
    (alt_rids, slip_rids): (&[u32], &[u32]),
    (per_read, cand_sites, hets): (&FlatReadObs, &[CandSite], &[Option<DiscoveredRnaVariant>]),
) -> Option<u8> {
    if alt_rids.len() < 3 || slip_rids.len() < 3 {
        return None;
    }
    let mut tables: FxHashMap<usize, [u32; 4]> = FxHashMap::default();
    for (is_alt, rids) in [(true, alt_rids), (false, slip_rids)] {
        for &r in rids {
            for o in decode_obs(per_read.slice(r as usize)) {
                let h = (o >> 1) as usize;
                if hets.get(h).is_some_and(Option::is_some)
                    && cand_sites[h].chrom_id == site.chrom_id
                    && cand_sites[h].pos.abs_diff(site.pos) <= 100_000
                {
                    let slot = (usize::from(is_alt) << 1) | usize::from(o & 1 == 1);
                    tables.entry(h).or_insert([0; 4])[slot] += 1;
                }
            }
        }
    }
    let mut best: Option<u8> = None;
    for &[n00, n01, n10, n11] in tables.values() {
        let (cis, trans) = (n00 + n11, n01 + n10);
        let minor = if cis >= trans {
            n00.min(n11)
        } else {
            n01.min(n10)
        };
        let disc = cis.min(trans);
        let denom = f64::from(n10 + n11)
            * f64::from(n00 + n01)
            * f64::from(n01 + n11)
            * f64::from(n00 + n10);
        let d = f64::from(n11) * f64::from(n00) - f64::from(n10) * f64::from(n01);
        let r2 = if denom > 0.0 { (d * d) / denom } else { 0.0 };
        if minor >= 3 && disc < minor && r2 >= 0.65 {
            let p = fisher_exact_two_sided_2x2(n00, n01, n10, n11);
            if p <= 0.01 {
                let phred = (-10.0 * fmath::ln(p.max(1e-10)) / std::f64::consts::LN_10)
                    .round()
                    .clamp(14.0, 99.0) as u8;
                best = Some(best.map_or(phred, |b| b.max(phred)));
            }
        }
    }
    best
}

fn merge_extra_het_obs(read_obs: &mut ReadVarObs, extra: Vec<(usize, Vec<u32>, Vec<u32>)>) {
    if extra.is_empty() {
        return;
    }
    let mut touched = Vec::new();
    for (v_idx, alt_rids, slip_rids) in extra {
        for (is_alt, rids) in [(true, alt_rids), (false, slip_rids)] {
            for r in rids {
                if let Some(slot) = read_obs.get_mut(r as usize) {
                    slot.push((v_idx, is_alt));
                    touched.push(r as usize);
                }
            }
        }
    }
    touched.sort_unstable();
    touched.dedup();
    for r in touched {
        read_obs[r].sort_by_key(|&(v, _)| v);
    }
}

/// `[depth, alt count]` per site, computed one chromosome per task (`#378`): allocates one total
/// site-count array across all chromosomes instead of duplicating `n_sites` 32x across threads.
fn site_counts_by_chrom(
    per_read: &FlatReadObs,
    cand_sites: &[CandSite],
    reads_by_chrom: &[Vec<u32>],
) -> Vec<[u32; 2]> {
    let n_chroms = reads_by_chrom.len();
    let mut ranges = vec![(0usize, 0usize); n_chroms];
    let mut i = 0usize;
    while i < cand_sites.len() {
        let cid = usize::from(cand_sites[i].chrom_id);
        let lo = i;
        while i < cand_sites.len() && usize::from(cand_sites[i].chrom_id) == cid {
            i += 1;
        }
        if cid < n_chroms {
            ranges[cid] = (lo, i);
        }
    }
    let per_chr: Vec<Vec<[u32; 2]>> = (0..n_chroms)
        .into_par_iter()
        .map(|cid| {
            let (lo, hi) = ranges[cid];
            let mut c = vec![[0u32; 2]; hi - lo];
            if c.is_empty() {
                return c;
            }
            for &r_idx in &reads_by_chrom[cid] {
                for o in decode_obs(per_read.slice(r_idx as usize)) {
                    let s = (o >> 1) as usize;
                    if s >= lo && s < hi {
                        let e = &mut c[s - lo];
                        *e = [
                            e[0].saturating_add(1),
                            e[1].saturating_add(u32::from(o & 1 == 1)),
                        ];
                    }
                }
            }
            c
        })
        .collect();
    let mut out = vec![[0u32; 2]; cand_sites.len()];
    for (cid, counts) in per_chr.into_iter().enumerate() {
        let (lo, hi) = ranges[cid];
        out[lo..hi].copy_from_slice(&counts);
    }
    out
}

/// Each read's `(variant, is_alt)` at het sites (`het_idx[site]`, `usize::MAX` if none), in the
/// order a walk over the sites, each over its reads in read order, pushes them: a stable sort
/// of the read's het-site observations by site.
fn het_read_obs(per_read: &FlatReadObs, het_idx: &[usize]) -> ReadVarObs {
    let n = per_read.offsets.len().saturating_sub(1);
    (0..n)
        .into_par_iter()
        .map(|r_idx| {
            let het = |o: u64| Some(het_idx[(o >> 1) as usize]).filter(|&v| v != usize::MAX);
            let mut obs: Vec<u64> = decode_obs(per_read.slice(r_idx))
                .filter(|&o| het(o).is_some())
                .collect();
            obs.sort_by_key(|o| o >> 1);
            obs.into_iter()
                .filter_map(|o| Some((het(o)?, o & 1 == 1)))
                .collect()
        })
        .collect()
}

/// The site's het call from `[depth, ALT]` read counts, if any.
fn het_call(
    index: &VariantSplicedIndex,
    CandSite {
        chrom_id,
        pos: pos_0b,
        alt: alt_base,
        strand,
        ..
    }: CandSite,
    [depth, alt_count]: [u32; 2],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaVariant> {
    let ref_count = depth.saturating_sub(alt_count);
    let af = f64::from(alt_count) / f64::from(depth.max(1));
    let gq = compute_het_gq(ref_count, alt_count);
    let min_af = cfg.min_af.max(if depth >= 12 && (depth < 25 || gq < 55) {
        0.30
    } else {
        0.0
    });
    let is_het = depth >= cfg.min_depth
        && alt_count >= cfg.min_alt_count
        && (min_af..=cfg.max_af).contains(&af)
        && gq >= 14;
    is_het.then(|| DiscoveredRnaVariant {
        chrom_id,
        pos_0b,
        ref_base: index.chroms[chrom_id as usize].ref_seq[pos_0b as usize].to_ascii_uppercase(),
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
    })
}

/// The call of a site whose clean reads show (almost) only ALT: homozygous unless the other reads
/// share something that only a second haplotype explains ([`RivalCounts::second_haplotype`]).
/// Then that haplotype has another base, an indel, or variants next to the site, and each base is
/// heterozygous against all other reads (two records if neither haplotype has the REF base). Such
/// a call is not used for phasing.
fn call_without_ref_reads(
    index: &VariantSplicedIndex,
    site: CandSite,
    ([depth, alt_count], tally, phase_gq): (
        [u32; 2],
        Option<(AlleleTally, RivalCounts)>,
        Option<u8>,
    ),
    (model, cfg): (HomModel, &PhasingConfig),
) -> Vec<DiscoveredRnaVariant> {
    let g = site.pos as usize;
    let ref_b = index.chroms[usize::from(site.chrom_id)].ref_seq[g].to_ascii_uppercase();
    let site_key = (site.chrom_id, site.pos, ref_b, site.alt);
    let hom = || {
        let counts = (depth - alt_count, alt_count);
        try_build_hom_alt_variant(index, site_key, counts, model, site.strand)
    };
    let Some((tally, rivals)) = tally else {
        return Vec::from_iter(hom());
    };
    let alt = tally.alt();
    let is_het = rivals.second_haplotype(alt, &model) || phase_gq.is_some();
    if !is_het {
        let gq = |v: &DiscoveredRnaVariant| rivals.hom_gq((v.gq, alt), &model);
        return Vec::from_iter(hom().map(|v| DiscoveredRnaVariant { gq: gq(&v), ..v }));
    }
    let depth = tally.cover + rivals.bypassing();
    let het = |(alt_b, n): (u8, u32)| {
        let base = CandSite::new((site.chrom_id, site.pos, alt_b, site.strand), true);
        let v = het_call(index, base, [depth, n], cfg)?;
        let rival_gq = rivals.het_gq((v.gq, tally.alt()), &model);
        let gq = phase_gq.map_or(rival_gq, |pg| rival_gq.max(v.gq.min(pg)));
        Some(DiscoveredRnaVariant {
            ref_count: tally.reference(),
            gq,
            ..v
        })
    };
    tally.alt_bases(site.alt, ref_b).filter_map(het).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::SpliceStrand;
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
        let mut flat = FlatReadObs {
            data: Vec::new(),
            offsets: vec![0],
        };
        for r in &per_read {
            flat.data.extend_from_slice(&pack(r));
            flat.offsets.push(flat.data.len() as u64);
        }
        assert_eq!(het_read_obs(&flat, &het_idx), want);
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
        let mut flat = FlatReadObs {
            data: Vec::new(),
            offsets: vec![0],
        };
        for r in [&[4u64, 5, 5][..], &[5u64][..]] {
            flat.data.extend_from_slice(&pack(r));
            flat.offsets.push(flat.data.len() as u64);
        }
        let cands = [(10, b'A'), (20, b'C'), (30, b'G')]
            .map(|(pos, alt)| CandSite::new((0, pos, alt, SpliceStrand::Forward), true));
        assert_eq!(
            site_counts_by_chrom(&flat, &cands, &[vec![0, 1]]),
            vec![[0, 0], [0, 0], [4, 3]]
        );
        // a corrupt over-long varint (11 continuation bytes) ends the stream, no shift overflow
        let mut bad = pack(&[6]);
        bad.extend([0x80; 11]);
        assert_eq!(decode_obs(&bad).collect::<Vec<_>>(), vec![6]);
    }

    /// Reference oracle matching the original linear-scan `probe_9mer_allele`.
    fn probe_9mer_oracle(
        ref_seq: &[u8],
        seq: &[u8],
        (g_pos, q_center): (usize, usize),
        (alt_b, max_mm): (u8, usize),
    ) -> Option<(bool, isize)> {
        if g_pos < 4 || g_pos + 5 > ref_seq.len() || seq.len() < 9 {
            return None;
        }
        let (l_flank, r_flank) = (&ref_seq[g_pos - 4..g_pos], &ref_seq[g_pos + 1..g_pos + 5]);
        let (ref_b, lo, hi) = (
            ref_seq[g_pos].to_ascii_uppercase(),
            q_center.saturating_sub(48).max(4),
            (q_center + 48).min(seq.len() - 5),
        );
        let mut best: Option<((usize, usize), (bool, isize))> = None;
        for q in lo..=hi {
            let b = seq[q].to_ascii_uppercase();
            if b != alt_b && b != ref_b {
                continue;
            }
            let mm: usize = (0..4)
                .map(|i| {
                    let (l, r) = (seq[q - 4 + i], seq[q + 1 + i]);
                    let n = l.eq_ignore_ascii_case(&b'N') || r.eq_ignore_ascii_case(&b'N');
                    usize::from(!l.eq_ignore_ascii_case(&l_flank[i]))
                        + usize::from(!r.eq_ignore_ascii_case(&r_flank[i]))
                        + 2 * usize::from(n)
                })
                .sum();
            let dq = [0, q.cast_signed() - q_center.cast_signed()][usize::from(mm == 0)];
            if mm <= max_mm && best.is_none_or(|(k, _)| (mm, q.abs_diff(q_center)) < k) {
                best = Some(((mm, q.abs_diff(q_center)), (b == alt_b, dq)));
            }
        }
        best.map(|(_, hit)| hit)
    }

    #[test]
    fn probe_9mer_spiral_matches_linear_oracle() {
        let mut rng = ChaCha8Rng::seed_from_u64(9_001);
        let alphabet = b"ACGTacgtNnR!0";
        for case in 0..25_000 {
            let rlen: usize = rng.gen_range(9..140);
            let qlen: usize = rng.gen_range(7..160);
            let ref_seq: Vec<u8> = (0..rlen)
                .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
                .collect();
            let mut seq: Vec<u8> = (0..qlen)
                .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
                .collect();
            let g_pos = rng.gen_range(0..rlen);
            let q_center = rng.gen_range(0..qlen + 64);
            let alt_b = b"ACGT"[rng.gen_range(0..4)];
            let max_mm = rng.gen_range(0..=2);
            // Plant exact or 1-mm windows at symmetric distances to stress tie-breaking.
            let mid = q_center.clamp(4, qlen.saturating_sub(5).max(4));
            if case % 3 == 0
                && g_pos >= 4
                && g_pos + 5 <= rlen
                && qlen >= 19
                && mid >= 6
                && mid + 7 <= qlen
            {
                let d: usize = rng.gen_range(0..=2);
                for p in [mid.saturating_sub(d), (mid + d).min(qlen - 5)] {
                    seq[p - 4..p + 5].copy_from_slice(&ref_seq[g_pos - 4..g_pos + 5]);
                    if rng.gen_bool(0.5) {
                        seq[p] = alt_b;
                    }
                    if rng.gen_bool(0.3) {
                        seq[p - 4..p + 5].make_ascii_lowercase();
                    }
                }
            }
            let got = crate::phasing_probe::probe_9mer_allele(
                &ref_seq,
                &seq,
                (g_pos, q_center),
                (alt_b, max_mm, 48),
            );
            let want = probe_9mer_oracle(&ref_seq, &seq, (g_pos, q_center), (alt_b, max_mm));
            assert_eq!(got, want, "case {case} g={g_pos} qc={q_center} mm={max_mm}");
        }
    }

    #[test]
    fn het_call_keeps_high_gq_ase_skewed_minor_hap_and_drops_shallow_noise() {
        use crate::aligner::IndexContig;
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: vec![b'G'; 100],
            }],
            &[],
            &[],
        );
        let cfg = PhasingConfig::default();
        let site = CandSite::new((0, 50, b'A', SpliceStrand::Forward), true);
        let deep = het_call(&idx, site, [100, 27], &cfg).expect("high-GQ ASE het");
        assert!(deep.gq >= 30 && deep.class == VariantClass::GermlineHet);
        assert!(het_call(&idx, site, [15, 4], &cfg).is_none());
    }
}
