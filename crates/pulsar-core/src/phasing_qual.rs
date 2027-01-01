// loc-allow: quality bins and genotype likelihoods with their tests
//! Clean-room 2-bit base-quality storage (`FlatQualBins`) and decoupled Q-bin genotype likelihood
//! calling for ONT direct RNA (`OntDrna`, Li 2011 + empirical `#403` error calibration).

use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::config::LongReadPlatform;
use crate::fmath;
use crate::phasing::phasing_error::{
    homopolymer_flank_len, is_bio_mod_motif, is_editing_base_pair,
};
use crate::phasing::{DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass};
use crate::phasing_model::HomModel;
use crate::phasing_probe::CandSite;
use crate::phasing_sites::FlatReadObs;
use crate::splicing::SpliceStrand;
use crate::stats::exact_beta_binomial_two_sided_p;
use rayon::prelude::*;

/// Empirical ONT direct RNA 4-bin substitution error rates (`Q<10`, `Q10-14`, `Q15-19`, `Q>=20`).
pub(crate) const ONT_DRNA_BIN_ERROR_RATES: [f64; 4] = [0.1144, 0.0302, 0.0106, 0.0037];

/// Default quality bin (`Q 15..=19`, `e = 0.0106`) when a read lacks per-base QUAL bytes.
pub(crate) const DEFAULT_Q_BIN: u8 = 2;

const LN_TO_PHRED: f64 = 10.0 / std::f64::consts::LN_10;

/// Per-read quality bins parallel to [`ReadVarObs`].
pub(crate) type ReadQualBins = Vec<Vec<u8>>;

/// Per-site 4-bin REF and ALT read counts (`Q<10`, `Q10-14`, `Q15-19`, `Q>=20`).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SiteQualCounts {
    pub(crate) ref_bins: [u32; 4],
    pub(crate) alt_bins: [u32; 4],
}

impl SiteQualCounts {
    #[inline]
    pub(crate) const fn ref_total(self) -> u32 {
        self.ref_bins[0] + self.ref_bins[1] + self.ref_bins[2] + self.ref_bins[3]
    }
    #[inline]
    pub(crate) const fn alt_total(self) -> u32 {
        self.alt_bins[0] + self.alt_bins[1] + self.alt_bins[2] + self.alt_bins[3]
    }
    #[inline]
    pub(crate) const fn depth(self) -> u32 {
        self.ref_total().saturating_add(self.alt_total())
    }
    #[inline]
    pub(crate) const fn alt_hiq(self) -> u32 {
        self.alt_bins[2] + self.alt_bins[3]
    }
    #[inline]
    pub(crate) const fn alt_q10(self) -> u32 {
        self.alt_bins[1] + self.alt_bins[2] + self.alt_bins[3]
    }
}

/// Map Phred+33 ASCII quality byte to 2-bit bin (`0: Q<10`, `1: Q10-14`, `2: Q15-19`, `3: Q>=20`).
#[inline]
#[must_use]
pub(crate) const fn phred_ascii_to_bin(q_ascii: u8) -> u8 {
    match q_ascii.saturating_sub(33) {
        0..=9 => 0,
        10..=14 => 1,
        15..=19 => 2,
        _ => 3,
    }
}

/// Flat 2-bit-per-base quality-bin buffer sharing [`crate::seq_flat::FlatSeqStore::offsets`].
#[derive(Debug, Clone)]
pub struct FlatQualBins<'a> {
    data: Vec<u8>,
    offsets: &'a [u64],
}

/// Bins of reads with base offsets `bounds`, from the byte of the first read's first base on.
fn pack_quals<Q: AsRef<[u8]>>(quals: &[Q], bounds: &[&[u64]]) -> Vec<u8> {
    let at = |r: Option<&&[u64]>, i: usize| r.and_then(|b| b.get(i)).copied().unwrap_or(0);
    let base = at(bounds.first(), 0) & !3;
    let index = |p: u64| usize::try_from(p - base).unwrap_or(usize::MAX);
    let mut out = vec![0u8; index(at(bounds.last(), 1)).div_ceil(4)];
    for (qual, b) in quals.iter().zip(bounds) {
        let (lo, hi, qual) = (index(at(Some(b), 0)), index(at(Some(b), 1)), qual.as_ref());
        let known = qual.len() == hi - lo;
        for (i, p) in (lo..hi).enumerate() {
            let bin = if known {
                phred_ascii_to_bin(qual[i])
            } else {
                DEFAULT_Q_BIN
            };
            out[p >> 2] |= bin << ((p & 3) << 1);
        }
    }
    out
}

impl<'a> FlatQualBins<'a> {
    /// Allocate a zero-initialized 2-bit quality buffer matching `offsets`.
    #[must_use]
    pub fn new(offsets: &'a [u64]) -> Self {
        let total = offsets.last().copied().unwrap_or(0);
        let bytes = usize::try_from(total.div_ceil(4)).unwrap_or(0);
        Self {
            data: vec![0u8; bytes],
            offsets,
        }
    }

    /// Build a [`FlatQualBins`] directly from per-read Phred+33 quality slices (tests).
    #[cfg(test)]
    #[must_use]
    pub fn from_qual_slices<Q: AsRef<[u8]> + Sync>(offsets: &'a [u64], quals: &[Q]) -> Self {
        let mut me = Self::new(offsets);
        me.set_read_quals(0, quals);
        me
    }

    /// Store the bins of consecutive reads from `first` on, each once, packed in parallel
    /// (`DEFAULT_Q_BIN` for a read whose qualities have another length).
    pub fn set_read_quals<Q: AsRef<[u8]> + Sync>(&mut self, first: usize, quals: &[Q]) {
        const READS: usize = 64;
        let Some(offsets) = self.offsets.get(first..=first + quals.len()) else {
            return;
        };
        let packed: Vec<Vec<u8>> = quals
            .par_chunks(READS)
            .zip(offsets.par_windows(2).chunks(READS))
            .map(|(quals, bounds)| pack_quals(quals, &bounds))
            .collect();
        for (part, start) in packed.iter().zip(offsets.iter().step_by(READS)) {
            let at = usize::try_from(start >> 2).unwrap_or(usize::MAX);
            // Two parts can share a byte; each leaves the bases of the other at 0.
            for (dst, src) in self.data.iter_mut().skip(at).zip(part) {
                *dst |= src;
            }
        }
    }

    /// Return the 2-bit quality bin at raw (FASTQ-oriented) offset `raw_q` of `read_idx`.
    #[inline]
    #[must_use]
    pub fn get_raw(&self, read_idx: usize, raw_q: usize) -> u8 {
        let (Some(&start), Some(&end)) =
            (self.offsets.get(read_idx), self.offsets.get(read_idx + 1))
        else {
            return DEFAULT_Q_BIN;
        };
        let len = usize::try_from(end.saturating_sub(start)).unwrap_or(0);
        if raw_q >= len {
            return DEFAULT_Q_BIN;
        }
        let base_idx = start + raw_q as u64;
        let byte_idx = usize::try_from(base_idx >> 2).unwrap_or(usize::MAX);
        let shift = u32::try_from((base_idx & 3) << 1).unwrap_or(0);
        self.data
            .get(byte_idx)
            .map_or(DEFAULT_Q_BIN, |&b| (b >> shift) & 0b11)
    }
}

/// Pack `(site, is_alt, q_bin)` into a `u64` word: `(site << 3) | ((q_bin & 3) << 1) | is_alt`.
#[inline]
#[must_use]
pub(crate) const fn pack_qual_obs(site: usize, is_alt: bool, q_bin: u8) -> u64 {
    ((site as u64) << 3) | ((q_bin as u64 & 3) << 1) | (is_alt as u64)
}

/// Unpack a [`pack_qual_obs`] word into `(site, is_alt, q_bin)`.
#[inline]
#[must_use]
pub(crate) const fn unpack_qual_obs(o: u64) -> (usize, bool, u8) {
    ((o >> 3) as usize, (o & 1) == 1, ((o >> 1) & 3) as u8)
}

/// Append a [`pack_qual_obs`] word as a LEB128 varint of `(zigzag(site_delta) << 3) | (q_bin << 1) | is_alt`.
#[expect(
    clippy::cast_possible_truncation,
    reason = "LEB128: each byte keeps only the low 7 bits"
)]
pub(crate) fn push_obs_qual(buf: &mut Vec<u8>, prev: &mut u64, o: u64) {
    let site = o >> 3;
    let d = site.wrapping_sub(*prev);
    *prev = site;
    let z = (d << 1) ^ 0u64.wrapping_sub(d >> 63);
    debug_assert!(z >> 61 == 0, "site delta {d} too large to pack with q_bin");
    let mut v = (z << 3) | (o & 0b111);
    while v >= 0x80 {
        buf.push((v & 0x7f) as u8 | 0x80);
        v >>= 7;
    }
    buf.push(v as u8);
}

/// Decode observations packed by [`push_obs_qual`], stopping cleanly on truncated/over-long input.
pub(crate) fn decode_obs_qual(buf: &[u8]) -> impl Iterator<Item = u64> + '_ {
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
        let z = v >> 3;
        prev = prev.wrapping_add((z >> 1) ^ 0u64.wrapping_sub(z & 1));
        Some((prev << 3) | (v & 0b111))
    })
}

/// Group `MAPQ >= min_mapq` read indices by chromosome.
pub(crate) fn group_reads_by_chrom(
    n_chroms: usize,
    alignments: &[Option<LongReadAlignment>],
    min_mapq: u8,
) -> Vec<Vec<u32>> {
    let mut out = vec![Vec::<u32>::new(); n_chroms];
    for (r_idx, aln) in alignments.iter().enumerate() {
        if let Some(a) = aln.as_ref().filter(|a| a.mapq >= min_mapq)
            && let (Some(slot), Ok(ri)) =
                (out.get_mut(usize::from(a.chrom_id)), u32::try_from(r_idx))
        {
            slot.push(ri);
        }
    }
    out
}

/// Per-site [`SiteQualCounts`] from a `push_obs_qual`-packed [`FlatReadObs`].
pub(crate) fn site_qual_counts_by_chrom(
    per_read: &FlatReadObs,
    cand_sites: &[CandSite],
    reads_by_chrom: &[Vec<u32>],
) -> Vec<SiteQualCounts> {
    let n_chroms = reads_by_chrom.len();
    let (mut ranges, mut i) = (vec![(0usize, 0usize); n_chroms], 0usize);
    while i < cand_sites.len() {
        let (cid, lo) = (usize::from(cand_sites[i].chrom_id), i);
        while i < cand_sites.len() && usize::from(cand_sites[i].chrom_id) == cid {
            i += 1;
        }
        if cid < n_chroms {
            ranges[cid] = (lo, i);
        }
    }
    let per_chr: Vec<Vec<SiteQualCounts>> = (0..n_chroms)
        .into_par_iter()
        .map(|cid| {
            let (lo, hi) = ranges[cid];
            let mut c = vec![SiteQualCounts::default(); hi - lo];
            if c.is_empty() {
                return c;
            }
            for &r_idx in &reads_by_chrom[cid] {
                for o in decode_obs_qual(per_read.slice(r_idx as usize)) {
                    let (s, is_alt, qb) = unpack_qual_obs(o);
                    if (lo..hi).contains(&s) {
                        let bins = if is_alt {
                            &mut c[s - lo].alt_bins
                        } else {
                            &mut c[s - lo].ref_bins
                        };
                        bins[usize::from(qb & 3)] = bins[usize::from(qb & 3)].saturating_add(1);
                    }
                }
            }
            c
        })
        .collect();
    let mut out = vec![SiteQualCounts::default(); cand_sites.len()];
    for (cid, counts) in per_chr.into_iter().enumerate() {
        let (lo, hi) = ranges[cid];
        out[lo..hi].copy_from_slice(&counts);
    }
    out
}

pub(crate) fn connected_components(adj: &[Vec<(usize, i32)>]) -> Vec<Vec<usize>> {
    let (mut visited, mut comps) = (vec![false; adj.len()], Vec::new());
    for start in 0..adj.len() {
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        let (mut comp, mut queue) = (Vec::new(), vec![start]);
        visited[start] = true;
        while let Some(u) = queue.pop() {
            comp.push(u);
            for &(v, _) in &adj[u] {
                if !std::mem::replace(&mut visited[v], true) {
                    queue.push(v);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

pub(crate) fn build_kruskal_spanning_tree(
    local_adj: &[Vec<(usize, i32)>],
) -> Vec<Vec<(usize, i32)>> {
    let k = local_adj.len();
    let mut cand_edges: Vec<_> = local_adj
        .iter()
        .enumerate()
        .flat_map(|(u, nbrs)| {
            nbrs.iter()
                .filter(move |&&(v, _)| u < v)
                .map(move |&(v, j)| (u, v, j))
        })
        .collect();
    cand_edges.sort_by(|a, b| {
        b.2.unsigned_abs()
            .cmp(&a.2.unsigned_abs())
            .then_with(|| (a.0, a.1).cmp(&(b.0, b.1)))
    });
    let mut parent: Vec<usize> = (0..k).collect();
    let find_root = |parent: &mut [usize], mut x: usize| {
        while parent[x] != x {
            (parent[x], x) = (parent[parent[x]], parent[x]);
        }
        x
    };
    let mut tree_adj = vec![Vec::new(); k];
    for (u, v, j_uv) in cand_edges {
        let (ru, rv) = (find_root(&mut parent, u), find_root(&mut parent, v));
        if ru != rv {
            parent[rv] = ru;
            tree_adj[u].push((v, j_uv));
            tree_adj[v].push((u, j_uv));
        }
    }
    tree_adj
}

/// Quality weight for MEC tie-breaking / orientation only (raw counts govern `r^2`/`edge_ok`).
#[inline]
const fn mec_qual_weight(q_bin: u8) -> i32 {
    const W: [i32; 4] = [1, 2, 4, 6];
    W[(q_bin & 3) as usize]
}

/// Apply per-read quality tie-breaking / orientation weights to an adjacency graph built from raw
/// counts (`r^2`, `edge_ok`, and `ASE-skew` remain strictly raw-count).
pub(crate) fn apply_qual_orientation(
    adj: &mut [Vec<(usize, i32)>],
    read_obs: &ReadVarObs,
    read_qbins: &[Vec<u8>],
    variants: &[DiscoveredRnaVariant],
    het_only: bool,
) {
    let mut qj: rustc_hash::FxHashMap<(usize, usize), i32> = rustc_hash::FxHashMap::default();
    let mut buf = Vec::new();
    for (r_idx, obs) in read_obs.iter().enumerate() {
        if obs.len() < 2 {
            continue;
        }
        let q_row = read_qbins.get(r_idx);
        buf.clear();
        for (pos, &(vi, a)) in obs.iter().enumerate() {
            if !het_only || variants[vi].class == VariantClass::GermlineHet {
                let qb = q_row.and_then(|r| r.get(pos).copied()).unwrap_or(2);
                buf.push((vi, a, qb));
            }
        }
        for i in 0..buf.len() {
            for j in (i + 1)..buf.len().min(i + 12) {
                let ((u, au, qu), (v, av, qv)) =
                    [(buf[j], buf[i]), (buf[i], buf[j])][usize::from(buf[i].0 <= buf[j].0)];
                if variants[u].chrom_id == variants[v].chrom_id
                    && variants[v].pos_0b.saturating_sub(variants[u].pos_0b) <= 100_000
                {
                    let w = mec_qual_weight(qu) * mec_qual_weight(qv);
                    let delta = if au == av { w } else { -w };
                    let e = qj.entry((u, v)).or_insert(0);
                    *e = e.saturating_add(delta);
                }
            }
        }
    }
    for (u, nbrs) in adj.iter_mut().enumerate() {
        for (v, j_uv) in nbrs.iter_mut() {
            let key = if u <= *v { (u, *v) } else { (*v, u) };
            if let Some(&q_val) = qj.get(&key).filter(|&&q| q != 0) {
                *j_uv = q_val;
            }
        }
    }
}

#[inline]
const fn is_transition(ref_b: u8, alt_b: u8) -> bool {
    matches!(
        (ref_b, alt_b),
        (b'A', b'G') | (b'T', b'C') | (b'C', b'T') | (b'G', b'A')
    )
}

/// Context-error multiplier `(ctx_mult, is_mod)` from transition type, HP flank (`#403`), and
/// `OntDrna` modification/editing motif.
fn drna_context_error(
    index: &VariantSplicedIndex,
    cid: u8,
    pos_0b: u32,
    (ref_b, alt_b): (u8, u8),
) -> (f64, bool) {
    let hp_len = index
        .chroms
        .get(usize::from(cid))
        .map_or(0, |c| homopolymer_flank_len(&c.ref_seq, pos_0b as usize, 2));
    let is_mod = is_bio_mod_motif(
        index,
        cid,
        pos_0b,
        (ref_b, alt_b),
        LongReadPlatform::OntDrna,
    );
    let tr_mult = [1.0, 1.4][usize::from(is_transition(ref_b, alt_b))];
    let hp_mult = [1.0, 1.0, 1.08, 1.30][hp_len.min(3)];
    let mod_mult = [1.0, 1.6][usize::from(is_mod)];
    (tr_mult * hp_mult * mod_mult, is_mod)
}

/// Per-site Phred-scaled Q-bin genotype likelihood ratios (Li 2011).
#[derive(Debug, Clone, Copy)]
pub(crate) struct DrnaSiteScores {
    pub(crate) gq_het: u8,
    pub(crate) lr_het_vs_ref: f64,
    pub(crate) lr_hom_vs_ref: f64,
    pub(crate) lr_hom_vs_skew: f64,
}

/// Compute decoupled per-bin Li (2011) genotype likelihoods using empirical ONT Q-bin error rates.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
#[must_use]
pub(crate) fn drna_site_scores(q: SiteQualCounts, ctx_mult: f64, max_af: f64) -> DrnaSiteScores {
    let (ref_tot, alt_tot) = (q.ref_total(), q.alt_total());
    let tot = ref_tot.saturating_add(alt_tot);
    if tot == 0 {
        return DrnaSiteScores {
            gq_het: 0,
            lr_het_vs_ref: 0.0,
            lr_hom_vs_ref: 0.0,
            lr_hom_vs_skew: 0.0,
        };
    }
    let f_hat = (f64::from(alt_tot) / f64::from(tot)).clamp(0.25, max_af);
    let (mut ll_ref, mut ll_hom, mut ll_half, mut ll_fhat, mut ll_skew) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (b, &e_tot) in ONT_DRNA_BIN_ERROR_RATES.iter().enumerate() {
        let (r, k) = (f64::from(q.ref_bins[b]), f64::from(q.alt_bins[b]));
        if r == 0.0 && k == 0.0 {
            continue;
        }
        let e_spec = (e_tot / 3.0 * ctx_mult).clamp(1e-4, 0.45);
        let p_match = (1.0 - e_tot).max(0.55);
        let p_half = f64::midpoint(p_match, e_spec);
        let p_alt_f = f_hat * p_match + (1.0 - f_hat) * e_spec;
        let p_ref_f = (1.0 - f_hat) * p_match + f_hat * e_spec;
        let p_alt_sk = max_af * p_match + (1.0 - max_af) * e_spec;
        let p_ref_sk = (1.0 - max_af) * p_match + max_af * e_spec;
        ll_ref += r * fmath::ln(p_match) + k * fmath::ln(e_spec);
        ll_hom += k * fmath::ln(p_match) + r * fmath::ln(e_spec);
        ll_half += (r + k) * fmath::ln(p_half);
        ll_fhat += k * fmath::ln(p_alt_f) + r * fmath::ln(p_ref_f);
        ll_skew += k * fmath::ln(p_alt_sk) + r * fmath::ln(p_ref_sk);
    }
    let gq_het = ((ll_fhat - ll_ref.max(ll_hom)).max(0.0) * LN_TO_PHRED)
        .round()
        .min(99.0) as u8;
    DrnaSiteScores {
        gq_het,
        lr_het_vs_ref: (ll_half.max(ll_fhat) - ll_ref).max(0.0) * LN_TO_PHRED,
        lr_hom_vs_ref: (ll_hom - ll_ref).max(0.0) * LN_TO_PHRED,
        lr_hom_vs_skew: (ll_hom - ll_skew) * LN_TO_PHRED,
    }
}

/// Decoupled `OntDrna` heterozygous call from per-site Q-bin counts.
pub(crate) fn drna_het_call(
    index: &VariantSplicedIndex,
    site: CandSite,
    q: SiteQualCounts,
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaVariant> {
    let (ref_count, alt_count) = (q.ref_total(), q.alt_total());
    let depth = ref_count.saturating_add(alt_count);
    let af = f64::from(alt_count) / f64::from(depth.max(1));
    let ref_base =
        index.chroms[usize::from(site.chrom_id)].ref_seq[site.pos as usize].to_ascii_uppercase();
    let (ctx_mult, _) = drna_context_error(index, site.chrom_id, site.pos, (ref_base, site.alt));
    let scores = drna_site_scores(q, ctx_mult, cfg.max_af);
    let gq = scores.gq_het;
    let min_af = cfg.min_af.max(if depth >= 12 && (depth < 25 || gq < 55) {
        0.30
    } else {
        0.0
    });
    let is_het = depth >= cfg.min_depth
        && alt_count >= cfg.min_alt_count
        && (min_af..=cfg.max_af).contains(&af)
        && gq >= cfg.min_gq;
    is_het.then_some(DiscoveredRnaVariant {
        chrom_id: site.chrom_id,
        pos_0b: site.pos,
        ref_base,
        alt_base: site.alt,
        ref_count,
        alt_count,
        depth,
        af,
        gq,
        strand: site.strand,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    })
}

/// True if an `OntDrna` non-het site should enter homozygous-ALT evaluation (`>= 3` ALT reads).
#[inline]
pub(crate) fn drna_is_hom_candidate(q: SiteQualCounts, cfg: &PhasingConfig) -> bool {
    let (ref_cnt, alt_cnt) = (q.ref_total(), q.alt_total());
    let dp = ref_cnt.saturating_add(alt_cnt);
    alt_cnt >= 3
        && dp >= cfg.min_depth
        && (ref_cnt == 0 || f64::from(alt_cnt) / f64::from(dp) > cfg.max_af)
}

/// Q-weighted homozygous-ALT caller for `OntDrna`, replacing blunt `min_hom_depth = 8` and
/// `transition DP >= 18` walls with context-calibrated Q-bin LR + Beta-binomial skew-het check.
pub(crate) fn try_build_drna_hom_alt_variant(
    index: &VariantSplicedIndex,
    (cid, pos, ref_b, alt_b): (u8, u32, u8, u8),
    q: SiteQualCounts,
    (model, cfg): (HomModel, &PhasingConfig),
    strand: SpliceStrand,
) -> Option<DiscoveredRnaVariant> {
    let (ref_cnt, alt_cnt) = (q.ref_total(), q.alt_total());
    let dp = ref_cnt.saturating_add(alt_cnt);
    if alt_cnt < 3 || dp < cfg.min_depth {
        return None;
    }
    let af = f64::from(alt_cnt) / f64::from(dp);
    if ref_cnt > 0 && af <= cfg.max_af {
        return None;
    }
    let (ctx_mult, is_mod) = drna_context_error(index, cid, pos, (ref_b, alt_b));
    let scores = drna_site_scores(q, ctx_mult, cfg.max_af);
    let min_lr = [45.0, 55.0][usize::from(is_transition(ref_b, alt_b))];
    if scores.lr_hom_vs_ref < min_lr {
        return None;
    }
    // Reject correlated all-low-Q systematic error stacks.
    let qual_support = if is_mod {
        q.alt_hiq() >= 2 && f64::from(q.alt_hiq()) / f64::from(alt_cnt) >= 0.40
    } else {
        q.alt_hiq() >= 1 || q.alt_q10() >= 3
    };
    if !qual_support {
        return None;
    }
    // Beta-binomial skew-het guard when REF reads are present.
    if ref_cnt >= 2
        && scores.lr_hom_vs_skew < 0.0
        && exact_beta_binomial_two_sided_p(alt_cnt, dp, 0.5, 0.02) >= 0.05
    {
        return None;
    }
    Some(DiscoveredRnaVariant {
        chrom_id: cid,
        pos_0b: pos,
        ref_base: ref_b,
        alt_base: alt_b,
        ref_count: ref_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af,
        gq: model.hom_gq(ref_cnt, alt_cnt),
        strand,
        class: VariantClass::GermlineHomAlt,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    })
}

/// Relaxed Q-weighted unphased-singleton het gate for `OntDrna` (`ALT >= 4` + high-Q ALT share).
pub(crate) fn drna_singleton_passes(
    index: &VariantSplicedIndex,
    v: &DiscoveredRnaVariant,
    q: SiteQualCounts,
    cfg: &PhasingConfig,
) -> bool {
    if v.alt_count < 4 || v.ref_count < 2 || !(0.25..=cfg.max_af).contains(&v.af) {
        return false;
    }
    let (ctx_mult, is_mod) =
        drna_context_error(index, v.chrom_id, v.pos_0b, (v.ref_base, v.alt_base));
    let scores = drna_site_scores(q, ctx_mult, cfg.max_af);
    let hiq = q.alt_hiq();
    let hiq_share = f64::from(hiq) / f64::from(v.alt_count.max(1));
    let ase_ok = exact_beta_binomial_two_sided_p(v.alt_count, v.depth, 0.5, 0.02) >= 0.01;
    if !ase_ok {
        return false;
    }
    if is_mod {
        scores.lr_het_vs_ref >= 65.0 && scores.gq_het >= 25 && hiq >= 3 && hiq_share >= 0.55
    } else if is_transition(v.ref_base, v.alt_base) {
        scores.lr_het_vs_ref >= 55.0 && scores.gq_het >= 20 && hiq >= 2 && hiq_share >= 0.45
    } else {
        scores.lr_het_vs_ref >= 45.0 && scores.gq_het >= 18 && hiq >= 2 && hiq_share >= 0.40
    }
}

/// Unphased singleton handling on `OntDrna`: never reclassify to `RNA_EDIT` without an
/// ADAR/APOBEC/mod motif or `>= 3`-site cluster.
pub(crate) fn drna_reclassify_unphased_singleton(
    index: &VariantSplicedIndex,
    v: &mut DiscoveredRnaVariant,
    q: SiteQualCounts,
    (whole_genome, is_adar_cluster): (bool, bool),
    cfg: &PhasingConfig,
) {
    if v.class != VariantClass::GermlineHet || v.phase_set_1b.is_some() {
        return;
    }
    if drna_singleton_passes(index, v, q, cfg) || (!whole_genome && v.af >= 0.35) {
        return;
    }
    let has_motif = is_adar_cluster
        || is_bio_mod_motif(
            index,
            v.chrom_id,
            v.pos_0b,
            (v.ref_base, v.alt_base),
            LongReadPlatform::OntDrna,
        );
    if has_motif {
        let any_strand = whole_genome && v.strand == SpliceStrand::Unknown;
        let (is_atoi, is_ctou) = is_editing_base_pair(v, whole_genome, any_strand);
        if is_atoi || is_ctou {
            v.class = [VariantClass::RnaEditCtoU, VariantClass::RnaEditAtoI][usize::from(is_atoi)];
            return;
        }
    }
    if whole_genome {
        v.gq = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_qual_bins_round_trips_and_packs_varints() {
        let offsets = [0u64, 5, 9];
        let quals = [b"!)25I".as_slice(), b"04?I".as_slice()];
        let bins = FlatQualBins::from_qual_slices(&offsets, &quals);
        assert_eq!(
            (0..5).map(|i| bins.get_raw(0, i)).collect::<Vec<_>>(),
            vec![0, 0, 2, 3, 3]
        );
        assert_eq!(
            (0..4).map(|i| bins.get_raw(1, i)).collect::<Vec<_>>(),
            vec![2, 2, 3, 3]
        );
        let mut buf = Vec::new();
        let mut prev = 0u64;
        let items = [(3usize, true, 3u8), (4, false, 0), (120, true, 2)];
        for &(s, a, q) in &items {
            push_obs_qual(&mut buf, &mut prev, pack_qual_obs(s, a, q));
        }
        let dec: Vec<_> = decode_obs_qual(&buf).map(unpack_qual_obs).collect();
        assert_eq!(dec, items);
    }

    #[test]
    fn drna_scores_separate_high_q_from_low_q_hom_and_het() {
        let hiq_hom = SiteQualCounts {
            ref_bins: [0, 0, 0, 0],
            alt_bins: [0, 0, 2, 2],
        };
        let loq_hom = SiteQualCounts {
            ref_bins: [0, 0, 0, 1],
            alt_bins: [3, 0, 0, 0],
        };
        let s_hi = drna_site_scores(hiq_hom, 1.4, 0.78);
        let s_lo = drna_site_scores(loq_hom, 1.4, 0.78);
        assert!(s_hi.lr_hom_vs_ref > 80.0, "got {}", s_hi.lr_hom_vs_ref);
        assert!(s_lo.lr_hom_vs_ref < 25.0, "got {}", s_lo.lr_hom_vs_ref);
    }

    /// Reads share bytes across chunk and batch borders; each keeps its own bins.
    #[test]
    fn quality_bins_survive_shared_bytes_and_batches() {
        let quals: Vec<Vec<u8>> = (0..300usize)
            .map(|r| (0..r * 7 % 23).map(|i| b"!+05I"[(r + i) % 5]).collect())
            .collect();
        let missing = |r: usize| r % 50 == 49;
        let mut offsets = vec![0u64];
        for (r, q) in quals.iter().enumerate() {
            let len = q.len() + 3 * usize::from(missing(r));
            offsets.push(offsets[r] + len as u64);
        }
        let mut bins = FlatQualBins::new(&offsets);
        for (i, batch) in quals.chunks(131).enumerate() {
            bins.set_read_quals(131 * i, batch);
        }
        for (r, q) in quals.iter().enumerate() {
            for (i, &c) in q.iter().enumerate() {
                let want = if missing(r) {
                    DEFAULT_Q_BIN
                } else {
                    phred_ascii_to_bin(c)
                };
                assert_eq!(bins.get_raw(r, i), want, "read {r} base {i}");
            }
        }
    }
}
