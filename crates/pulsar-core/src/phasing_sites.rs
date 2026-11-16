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

/// Reads observing each candidate site, as CSR: site `s` has `obs[offs[s]..offs[s + 1]]`, each
/// `r_idx << 1 | is_alt` in read order (8 B per observation, not two 16 B copies).
fn collect_site_reads(
    index: &VariantSplicedIndex,
    oriented_reads: &[std::borrow::Cow<'_, [u8]>],
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[(u8, u32, u8, SpliceStrand)],
    sj_margin: u32,
) -> (Vec<usize>, Vec<u64>) {
    let per_read: Vec<Vec<u64>> = oriented_reads
        .par_iter()
        .zip(alignments.par_iter())
        .map(|(seq, aln_opt)| {
            let mut obs = Vec::new();
            if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15)
                && let Some(chr) = index.chroms.get(aln.chrom_id as usize)
            {
                probe_read_at_candidates(chr, seq, aln, (cand_sites, sj_margin), &mut |s, alt| {
                    obs.push((s as u64) << 1 | u64::from(alt));
                });
            }
            obs
        })
        .collect();
    let mut offs = vec![0usize; cand_sites.len() + 1];
    for &o in per_read.iter().flatten() {
        offs[(o >> 1) as usize + 1] += 1;
    }
    for s in 1..offs.len() {
        offs[s] += offs[s - 1];
    }
    let (mut next, mut obs) = (offs.clone(), vec![0u64; offs[cand_sites.len()]]);
    for (r_idx, read) in per_read.into_iter().enumerate() {
        for o in read {
            let slot = &mut next[(o >> 1) as usize];
            obs[*slot] = (r_idx as u64) << 1 | (o & 1);
            *slot += 1;
        }
    }
    (offs, obs)
}

pub(crate) fn genotype_and_collect_observations(
    index: &VariantSplicedIndex,
    oriented_reads: &[std::borrow::Cow<'_, [u8]>],
    alignments: &[Option<LongReadAlignment>],
    cand_sites: &[(u8, u32, u8, SpliceStrand)],
    cfg: &PhasingConfig,
) -> (Vec<DiscoveredRnaVariant>, ReadVarObs) {
    let (offs, site_obs) =
        collect_site_reads(index, oriented_reads, alignments, cand_sites, cfg.sj_margin);
    // A site's call reads only its own observations: sites are judged in parallel and kept in
    // site order; then only the het sites' reads are tagged, in that order.
    let judged: Vec<Option<(DiscoveredRnaVariant, bool)>> = (0..cand_sites.len())
        .into_par_iter()
        .map(|s| genotype_site(index, cand_sites[s], &site_obs[offs[s]..offs[s + 1]], cfg))
        .collect();
    let (mut variants, mut read_obs) = (Vec::new(), vec![Vec::new(); oriented_reads.len()]);
    for (s, (v, het)) in judged
        .into_iter()
        .enumerate()
        .filter_map(|(s, j)| Some((s, j?)))
    {
        if het {
            for &o in &site_obs[offs[s]..offs[s + 1]] {
                read_obs[(o >> 1) as usize].push((variants.len(), o & 1 == 1));
            }
        }
        variants.push(v);
    }
    (variants, read_obs)
}

/// The site's het call (`true`: its reads are tagged) or hom-alt call (`false`), if any.
fn genotype_site(
    index: &VariantSplicedIndex,
    (chrom_id, pos_0b, alt_base, strand): (u8, u32, u8, SpliceStrand),
    obs: &[u64],
    cfg: &PhasingConfig,
) -> Option<(DiscoveredRnaVariant, bool)> {
    let depth = u32::try_from(obs.len()).unwrap_or(u32::MAX);
    let alt_count = u32::try_from(obs.iter().filter(|&&o| o & 1 == 1).count()).unwrap_or(u32::MAX);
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
