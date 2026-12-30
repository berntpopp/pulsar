//! Genotyping of long-read candidate SNV sites: the reads covering each site, its het or hom-alt
//! call, and the per-read observations of the het sites that phasing links.
use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::config::LongReadPlatform;
use crate::fmath;
use crate::phasing::phasing_error::effective_platform;
use crate::phasing::phasing_qual::{
    FlatQualBins, ReadQualBins, compute_het_gq_weighted, decode_obs_qual, het_read_obs_with_quals,
    merge_extra_het_obs_with_quals, pack_qual_obs, push_obs_qual, site_qual_counts_by_chrom,
    unpack_qual_obs,
};
use crate::phasing::{DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass};
use crate::phasing_alleles::{AlleleSite, AlleleTally, tally_alleles};
use crate::phasing_mec::try_build_hom_alt_variant;
use crate::phasing_model::HomModel;
use crate::phasing_probe::{CandSite, probe_read_at_candidates, probe_read_at_candidates_with_pos};
use crate::phasing_rivals::RivalCounts;
use crate::seq_flat::ReadSeqs;
use crate::stats::{compute_het_gq, fisher_exact_two_sided_2x2};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

/// Flat varint-packed candidate observations across all reads (`#378`): one contiguous buffer +
/// `offsets` instead of millions of per-read heap `Vec<u8>` allocations.
pub(crate) struct FlatReadObs {
    data: Vec<u8>,
    offsets: Vec<u64>,
}

impl FlatReadObs {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub(crate) fn slice(&self, r_idx: usize) -> &[u8] {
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
    cfg: &PhasingConfig,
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
                if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= cfg.min_mapq)
                    && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
                {
                    let mut prev = 0u64;
                    reads.with_oriented_seq(r_idx, aln.is_rc, &mut seq_buf, |seq| {
                        probe_read_at_candidates(
                            chr,
                            seq,
                            aln,
                            (cand_sites, cfg.sj_margin, cfg.cigar_pileup_fallback),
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
    concat_obs_chunks(chunks, n)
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

/// Like [`probe_reads`], packing each observation's 2-bit `q_bin` into [`FlatReadObs`] via
/// [`push_obs_qual`] (`ont-drna` only).
fn probe_reads_with_quals<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    (reads, quals): (&R, &FlatQualBins<'_>),
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[CandSite],
    cfg: &PhasingConfig,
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
                if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= cfg.min_mapq)
                    && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
                {
                    let mut prev = 0u64;
                    reads.with_oriented_seq(r_idx, aln.is_rc, &mut seq_buf, |seq| {
                        probe_read_at_candidates_with_pos(
                            chr,
                            seq,
                            aln,
                            (cand_sites, cfg.sj_margin, cfg.cigar_pileup_fallback),
                            &mut |s, alt, raw_q| {
                                let qb = quals.get_raw(r_idx, raw_q);
                                push_obs_qual(&mut data, &mut prev, pack_qual_obs(s, alt, qb));
                            },
                        );
                    });
                }
                lens.push(u32::try_from(data.len() - start).unwrap_or(u32::MAX));
            }
            (data, lens)
        })
        .collect();
    concat_obs_chunks(chunks, n)
}

fn concat_obs_chunks(chunks: Vec<(Vec<u8>, Vec<u32>)>, n: usize) -> FlatReadObs {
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

type SiteCallPrep = (
    FlatReadObs,
    Vec<[u32; 2]>,
    Vec<Option<DiscoveredRnaVariant>>,
);

fn probe_and_call_hets<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    (reads, quals): (&R, Option<&FlatQualBins<'_>>),
    alignments: &[Option<LongReadAlignment>],
    (cand_sites, reads_by_chrom): (&[CandSite], &[Vec<u32>]),
    cfg: &PhasingConfig,
) -> (SiteCallPrep, bool) {
    if effective_platform(cfg) == LongReadPlatform::OntDrna
        && let Some(flat_quals) = quals
    {
        let per_read =
            probe_reads_with_quals(index, (reads, flat_quals), alignments, cand_sites, cfg);
        let q_counts = site_qual_counts_by_chrom(&per_read, cand_sites, reads_by_chrom);
        let counts: Vec<[u32; 2]> = q_counts
            .iter()
            .map(|(rb, ab)| {
                let alt: u32 = ab.iter().sum();
                let depth = alt.saturating_add(rb.iter().sum::<u32>());
                [depth, alt]
            })
            .collect();
        let hets: Vec<Option<DiscoveredRnaVariant>> = (0..cand_sites.len())
            .into_par_iter()
            .map(|s| {
                let (rb, ab) = q_counts[s];
                let gq = compute_het_gq_weighted(rb, ab);
                het_call_with_gq(index, cand_sites[s], counts[s], gq, cfg)
            })
            .collect();
        return ((per_read, counts, hets), true);
    }
    let per_read = probe_reads(index, reads, alignments, cand_sites, cfg);
    let counts = site_counts_by_chrom(&per_read, cand_sites, reads_by_chrom);
    let hets: Vec<Option<DiscoveredRnaVariant>> = (0..cand_sites.len())
        .into_par_iter()
        .map(|s| het_call(index, cand_sites[s], counts[s], cfg))
        .collect();
    ((per_read, counts, hets), false)
}

pub(crate) fn genotype_and_collect_observations_with_quals<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    (reads, quals): (&R, Option<&FlatQualBins<'_>>),
    alignments: &[Option<LongReadAlignment>],
    (cand_sites, reads_by_chrom): (&[CandSite], &[Vec<u32>]),
    cfg: &PhasingConfig,
) -> (Vec<DiscoveredRnaVariant>, ReadVarObs, Option<ReadQualBins>) {
    let ((per_read, counts, hets), has_qbin) = probe_and_call_hets(
        index,
        (reads, quals),
        alignments,
        (cand_sites, reads_by_chrom),
        cfg,
    );
    let model = HomModel::snv(cfg);
    let is_hom =
        |&s: &usize| hets[s].is_none() && model.supports(counts[s][0] - counts[s][1], counts[s][1]);
    let hom_sites: Vec<usize> = (0..cand_sites.len()).filter(is_hom).collect();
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
            let (base_tally, slip_reads) = match tally {
                Some((t, r, sr)) => (Some((t, r)), sr),
                None => (None, None),
            };
            let phase_gq = slip_reads.as_ref().and_then(|(ar, sr)| {
                phase_confirmed_slip_gq(
                    cand_sites[s],
                    (ar, sr),
                    (&per_read, cand_sites, &hets, has_qbin),
                )
            });
            let start_idx = variants.len();
            variants.extend(call_without_ref_reads(
                index,
                cand_sites[s],
                (counts[s], base_tally, phase_gq),
                (model, cfg),
            ));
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
    let (read_obs, read_qbins) = finish_het_read_obs(&per_read, &het_idx, extra_obs, has_qbin);
    (variants, read_obs, read_qbins)
}

fn finish_het_read_obs(
    per_read: &FlatReadObs,
    het_idx: &[usize],
    extra_obs: Vec<(usize, Vec<u32>, Vec<u32>)>,
    has_qbin: bool,
) -> (ReadVarObs, Option<ReadQualBins>) {
    if has_qbin {
        let (mut read_obs, mut read_qbins) = het_read_obs_with_quals(per_read, het_idx);
        merge_extra_het_obs_with_quals(&mut read_obs, &mut read_qbins, extra_obs);
        (read_obs, Some(read_qbins))
    } else {
        let mut read_obs = het_read_obs(per_read, het_idx);
        merge_extra_het_obs(&mut read_obs, extra_obs);
        (read_obs, None)
    }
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
    (per_read, cand_sites, hets, has_qbin): (
        &FlatReadObs,
        &[CandSite],
        &[Option<DiscoveredRnaVariant>],
        bool,
    ),
) -> Option<u8> {
    if alt_rids.len() < 3 || slip_rids.len() < 3 {
        return None;
    }
    let mut tables: FxHashMap<usize, [u32; 4]> = FxHashMap::default();
    let mut record = |is_alt: bool, h: usize, obs_alt: bool| {
        if hets.get(h).is_some_and(Option::is_some)
            && cand_sites[h].chrom_id == site.chrom_id
            && cand_sites[h].pos.abs_diff(site.pos) <= 100_000
        {
            let slot = (usize::from(is_alt) << 1) | usize::from(obs_alt);
            tables.entry(h).or_insert([0; 4])[slot] += 1;
        }
    };
    for (is_alt, rids) in [(true, alt_rids), (false, slip_rids)] {
        for &r in rids {
            let slice = per_read.slice(r as usize);
            if has_qbin {
                for o in decode_obs_qual(slice) {
                    let (h, obs_alt, _) = unpack_qual_obs(o);
                    record(is_alt, h, obs_alt);
                }
            } else {
                for o in decode_obs(slice) {
                    record(is_alt, (o >> 1) as usize, o & 1 == 1);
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
    site: CandSite,
    [depth, alt_count]: [u32; 2],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaVariant> {
    let ref_count = depth.saturating_sub(alt_count);
    let gq = compute_het_gq(ref_count, alt_count);
    het_call_with_gq(index, site, [depth, alt_count], gq, cfg)
}

/// The site's het call using a precomputed `gq` (either unweighted or 2-bit QUAL-weighted).
fn het_call_with_gq(
    index: &VariantSplicedIndex,
    CandSite {
        chrom_id,
        pos: pos_0b,
        alt: alt_base,
        strand,
        ..
    }: CandSite,
    [depth, alt_count]: [u32; 2],
    gq: u8,
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaVariant> {
    let ref_count = depth.saturating_sub(alt_count);
    let af = f64::from(alt_count) / f64::from(depth.max(1));
    let min_af = cfg.min_af.max(if depth >= 12 && (depth < 25 || gq < 55) {
        0.30
    } else {
        0.0
    });
    let is_het = depth >= cfg.min_depth
        && alt_count >= cfg.min_alt_count
        && (min_af..=cfg.max_af).contains(&af)
        && gq >= cfg.min_gq;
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
        try_build_hom_alt_variant(index, site_key, counts, (model, cfg), site.strand)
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
#[path = "phasing_sites_tests.rs"]
mod tests;
