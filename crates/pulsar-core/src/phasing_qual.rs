//! 2-bit base-quality storage (`FlatQualBins`), `FlatReadObs` quality-bin varint packing,
//! and empirical QUAL-weighted heterozygous `GQ` for `ont-drna` (`#420`, Wave 3 `P3.2`).

use crate::aligner_long::LongReadAlignment;
use crate::fmath;
use crate::phasing::ReadVarObs;
use crate::phasing_probe::CandSite;
use crate::phasing_sites::FlatReadObs;
use rayon::prelude::*;

/// Frozen Wave 0 `P0.6` HG002 empirical 4-bin mismatch rates for ONT direct RNA (`ont-drna`).
///
/// Bins: `0: Q < 10`, `1: Q 10..=14`, `2: Q 15..=19`, `3: Q >= 20`.
pub(crate) const ONT_DRNA_BIN_ERROR_RATES: [f64; 4] = [0.1144, 0.0302, 0.0106, 0.0037];

/// Default quality bin (`Q 15..=19`, `e = 0.0106`) when a read lacks per-base QUAL bytes.
pub const DEFAULT_Q_BIN: u8 = 2;

/// Per-read quality bins parallel to [`crate::phasing::ReadVarObs`].
pub(crate) type ReadQualBins = Vec<Vec<u8>>;

/// Map a Phred+33 ASCII quality byte to its 2-bit bin (`0: Q<10`, `1: Q10-14`, `2: Q15-19`, `3: Q>=20`).
#[inline]
#[must_use]
pub const fn phred_ascii_to_bin(q_ascii: u8) -> u8 {
    let q = q_ascii.saturating_sub(33);
    if q < 10 {
        0
    } else if q < 15 {
        1
    } else if q < 20 {
        2
    } else {
        3
    }
}

/// Flat 2-bit-per-base quality-bin buffer sharing [`crate::seq_flat::FlatSeqStore::offsets`].
#[derive(Debug, Clone)]
pub struct FlatQualBins<'a> {
    data: Vec<u8>,
    offsets: &'a [u64],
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
    #[must_use]
    pub fn from_qual_slices<Q: AsRef<[u8]>>(offsets: &'a [u64], quals: &[Q]) -> Self {
        let mut me = Self::new(offsets);
        for (idx, q) in quals.iter().enumerate() {
            me.set_read_qual(idx, q.as_ref());
        }
        me
    }

    /// Encode Phred+33 quality bytes for `read_idx`; fills [`DEFAULT_Q_BIN`] if length mismatches.
    pub fn set_read_qual(&mut self, read_idx: usize, qual: &[u8]) {
        let (Some(&start), Some(&end)) =
            (self.offsets.get(read_idx), self.offsets.get(read_idx + 1))
        else {
            return;
        };
        let len = usize::try_from(end.saturating_sub(start)).unwrap_or(0);
        if qual.len() == len {
            for (i, &q_ascii) in qual.iter().enumerate() {
                self.set_at(start + i as u64, phred_ascii_to_bin(q_ascii));
            }
        } else {
            for i in 0..len {
                self.set_at(start + i as u64, DEFAULT_Q_BIN);
            }
        }
    }

    #[inline]
    fn set_at(&mut self, base_idx: u64, bin: u8) {
        let byte_idx = usize::try_from(base_idx >> 2).unwrap_or(usize::MAX);
        if let Some(slot) = self.data.get_mut(byte_idx) {
            let shift = u32::try_from((base_idx & 3) << 1).unwrap_or(0);
            *slot = (*slot & !(0b11 << shift)) | ((bin & 0b11) << shift);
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

    /// Return the 2-bit quality bin at reference-oriented offset `oriented_q` of `read_idx`.
    #[inline]
    #[must_use]
    pub fn get_oriented(&self, read_idx: usize, oriented_q: usize, is_rc: bool) -> u8 {
        let (Some(&start), Some(&end)) =
            (self.offsets.get(read_idx), self.offsets.get(read_idx + 1))
        else {
            return DEFAULT_Q_BIN;
        };
        let len = usize::try_from(end.saturating_sub(start)).unwrap_or(0);
        if oriented_q >= len {
            return DEFAULT_Q_BIN;
        }
        let raw_q = if is_rc {
            len - 1 - oriented_q
        } else {
            oriented_q
        };
        self.get_raw(read_idx, raw_q)
    }

    /// Heap bytes used by the packed 2-bit buffer.
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        self.data.capacity()
    }
}

/// Pack `(site, is_alt, q_bin)` into a `u64` observation word: `(site << 3) | ((q_bin & 3) << 1) | is_alt`.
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

/// Empirical 2-bit QUAL-weighted heterozygous `GQ` (`0..=99`) for `ont-drna`.
///
/// Evaluates the per-bin Bernoulli mixture log-likelihood ratio of `0/1` (`f_hat` clamped to
/// `[0.20, 0.80]`) against `max(0/0, 1/1)` using the frozen Wave 0 `P0.6` HG002 mismatch rates
/// [`ONT_DRNA_BIN_ERROR_RATES`].
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "GQ clamped to 0..=99"
)]
#[must_use]
pub(crate) fn compute_het_gq_weighted(ref_bins: [u32; 4], alt_bins: [u32; 4]) -> u8 {
    let ref_tot: u32 = ref_bins.iter().sum();
    let alt_tot: u32 = alt_bins.iter().sum();
    let tot = ref_tot.saturating_add(alt_tot);
    if tot == 0 {
        return 0;
    }
    let f_hat = (f64::from(alt_tot) / f64::from(tot)).clamp(0.20, 0.80);
    let (mut ll_het, mut ll_hom_ref, mut ll_hom_alt) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (b, &e) in ONT_DRNA_BIN_ERROR_RATES.iter().enumerate() {
        let (r, k) = (f64::from(ref_bins[b]), f64::from(alt_bins[b]));
        if r == 0.0 && k == 0.0 {
            continue;
        }
        let p_alt = f_hat * (1.0 - e) + (1.0 - f_hat) * e;
        let p_ref = 1.0 - p_alt;
        ll_het += k * fmath::ln(p_alt) + r * fmath::ln(p_ref);
        ll_hom_ref += k * fmath::ln(e) + r * fmath::ln(1.0 - e);
        ll_hom_alt += k * fmath::ln(1.0 - e) + r * fmath::ln(e);
    }
    let llr = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    (llr * 4.342_944_8).round().min(99.0) as u8
}

/// Group `MAPQ >= min_mapq` read indices by chromosome.
pub(crate) fn group_reads_by_chrom(
    n_chroms: usize,
    alignments: &[Option<LongReadAlignment>],
    min_mapq: u8,
) -> Vec<Vec<u32>> {
    let mut reads_by_chrom = vec![Vec::<u32>::new(); n_chroms];
    for (r_idx, aln_opt) in alignments.iter().enumerate() {
        if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= min_mapq)
            && let Some(slot) = reads_by_chrom.get_mut(usize::from(aln.chrom_id))
            && let Ok(ri) = u32::try_from(r_idx)
        {
            slot.push(ri);
        }
    }
    reads_by_chrom
}

/// Per-site `([ref_bins; 4], [alt_bins; 4])` counts from a `push_obs_qual`-packed [`FlatReadObs`].
pub(crate) fn site_qual_counts_by_chrom(
    per_read: &FlatReadObs,
    cand_sites: &[CandSite],
    reads_by_chrom: &[Vec<u32>],
) -> Vec<([u32; 4], [u32; 4])> {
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
    let per_chr: Vec<Vec<([u32; 4], [u32; 4])>> = (0..n_chroms)
        .into_par_iter()
        .map(|cid| {
            let (lo, hi) = ranges[cid];
            let mut c = vec![([0u32; 4], [0u32; 4]); hi - lo];
            if c.is_empty() {
                return c;
            }
            for &r_idx in &reads_by_chrom[cid] {
                for o in decode_obs_qual(per_read.slice(r_idx as usize)) {
                    let (s, is_alt, qb) = unpack_qual_obs(o);
                    if s >= lo && s < hi {
                        let (rb, ab) = &mut c[s - lo];
                        let bin = usize::from(qb & 3);
                        if is_alt {
                            ab[bin] = ab[bin].saturating_add(1);
                        } else {
                            rb[bin] = rb[bin].saturating_add(1);
                        }
                    }
                }
            }
            c
        })
        .collect();
    let mut out = vec![([0u32; 4], [0u32; 4]); cand_sites.len()];
    for (cid, counts) in per_chr.into_iter().enumerate() {
        let (lo, hi) = ranges[cid];
        out[lo..hi].copy_from_slice(&counts);
    }
    out
}

/// Extract per-read het observations and parallel 2-bit quality bins in lockstep.
pub(crate) fn het_read_obs_with_quals(
    per_read: &FlatReadObs,
    het_idx: &[usize],
) -> (ReadVarObs, ReadQualBins) {
    let n = per_read.len();
    (0..n)
        .into_par_iter()
        .map(|r_idx| {
            let het = |s: usize| Some(het_idx[s]).filter(|&v| v != usize::MAX);
            let mut obs: Vec<u64> = decode_obs_qual(per_read.slice(r_idx))
                .filter(|&o| het(unpack_qual_obs(o).0).is_some())
                .collect();
            obs.sort_by_key(|o| o >> 3);
            let mut rv = Vec::with_capacity(obs.len());
            let mut rq = Vec::with_capacity(obs.len());
            for o in obs {
                let (s, alt, qb) = unpack_qual_obs(o);
                if let Some(v) = het(s) {
                    rv.push((v, alt));
                    rq.push(qb);
                }
            }
            (rv, rq)
        })
        .unzip()
}

/// Merge slip-confirmed extra het observations into `read_obs` and `read_qbins` in lockstep.
pub(crate) fn merge_extra_het_obs_with_quals(
    read_obs: &mut ReadVarObs,
    read_qbins: &mut ReadQualBins,
    extra: Vec<(usize, Vec<u32>, Vec<u32>)>,
) {
    if extra.is_empty() {
        return;
    }
    let mut touched = Vec::new();
    for (v_idx, alt_rids, slip_rids) in extra {
        for (is_alt, rids) in [(true, alt_rids), (false, slip_rids)] {
            for r in rids {
                let ri = r as usize;
                if let (Some(slot), Some(qslot)) = (read_obs.get_mut(ri), read_qbins.get_mut(ri)) {
                    slot.push((v_idx, is_alt));
                    qslot.push(DEFAULT_Q_BIN);
                    touched.push(ri);
                }
            }
        }
    }
    touched.sort_unstable();
    touched.dedup();
    for r in touched {
        let mut combined: Vec<_> = read_obs[r]
            .iter()
            .copied()
            .zip(read_qbins[r].iter().copied())
            .collect();
        combined.sort_by_key(|&((v, _), _)| v);
        read_obs[r] = combined.iter().map(|&(o, _)| o).collect();
        read_qbins[r] = combined.iter().map(|&(_, q)| q).collect();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq_flat::FlatSeqStore;

    #[test]
    fn phred_bin_boundaries_are_exact() {
        for (ch, want) in [
            (b'!', 0),
            (b'*', 0),
            (b'+', 1),
            (b'/', 1),
            (b'0', 2),
            (b'4', 2),
            (b'5', 3),
            (b'I', 3),
        ] {
            assert_eq!(phred_ascii_to_bin(ch), want, "ascii={ch}");
        }
    }

    #[test]
    fn flat_qual_round_trips_forward_and_rc() {
        let mut seqs = FlatSeqStore::new();
        seqs.push(b"ACGT");
        seqs.push(b"TTGCA");
        seqs.push(b"A");
        let quals = [b"!+05".as_slice(), b"50+!I".as_slice(), b"*".as_slice()];
        let flat = FlatQualBins::from_qual_slices(seqs.offsets(), &quals);

        let bins = |r: usize, n: usize, rc: bool| -> Vec<u8> {
            (0..n).map(|i| flat.get_oriented(r, i, rc)).collect()
        };
        assert_eq!(bins(0, 4, false), vec![0, 1, 2, 3]);
        assert_eq!(bins(0, 4, true), vec![3, 2, 1, 0]);
        assert_eq!(bins(1, 5, false), vec![3, 2, 1, 0, 3]);
        assert_eq!(bins(1, 5, true), vec![3, 0, 1, 2, 3]);
        assert_eq!(flat.get_raw(2, 0), 0);
        assert_eq!(flat.get_raw(2, 1), DEFAULT_Q_BIN);
        assert_eq!(flat.get_raw(99, 0), DEFAULT_Q_BIN);
    }

    #[test]
    fn qual_obs_varint_round_trips_all_bins_and_deltas() {
        let items = [
            (0usize, false, 0u8),
            (1, true, 1),
            (2, false, 2),
            (100, true, 3),
            (50, false, 0),
            (50, true, 3),
            (10_000, true, 2),
        ];
        let mut buf = Vec::new();
        let mut prev = 0u64;
        for &(s, alt, qb) in &items {
            push_obs_qual(&mut buf, &mut prev, pack_qual_obs(s, alt, qb));
        }
        let got: Vec<_> = decode_obs_qual(&buf).map(unpack_qual_obs).collect();
        assert_eq!(got, items);
    }

    #[test]
    fn weighted_het_gq_penalizes_low_q_fp_and_rewards_high_q_true_het() {
        // Depth 9 (6 REF, 3 ALT): all Q<10 FP gets GQ < 14, whereas all Q>=20 gets strong GQ.
        let gq_low = compute_het_gq_weighted([6, 0, 0, 0], [3, 0, 0, 0]);
        let gq_mid1 = compute_het_gq_weighted([0, 6, 0, 0], [0, 3, 0, 0]);
        let gq_mid2 = compute_het_gq_weighted([0, 0, 6, 0], [0, 0, 3, 0]);
        let gq_high = compute_het_gq_weighted([0, 0, 0, 6], [0, 0, 0, 3]);
        assert!(gq_low < 14, "low-Q FP pileup should fail min_gq: {gq_low}");
        assert!(gq_low < gq_mid1 && gq_mid1 < gq_mid2 && gq_mid2 < gq_high);
        assert!(
            gq_high >= 40,
            "high-Q true het should get high GQ: {gq_high}"
        );

        // High-Q REF with low-Q ALT sequencing errors gets strongly penalized.
        let gq_err_alt = compute_het_gq_weighted([0, 0, 6, 0], [3, 0, 0, 0]);
        assert!(
            gq_err_alt < 14,
            "low-Q ALT errors should fail min_gq: {gq_err_alt}"
        );

        // Shallow depth 4 (2 REF, 2 ALT): Q<10 fails min_gq=14 while Q>=20 passes strongly.
        let gq_d4_low = compute_het_gq_weighted([2, 0, 0, 0], [2, 0, 0, 0]);
        let gq_d4_high = compute_het_gq_weighted([0, 0, 0, 2], [0, 0, 0, 2]);
        assert!(
            gq_d4_low < 14 && gq_d4_high >= 30,
            "d4: {gq_d4_low} vs {gq_d4_high}"
        );
    }
}
