//! Native VCF-Free Long-Read RNA Small Indel (`1..=15 bp`) & Dense MNP (`<= 4 bp`) Discovery and Phasing (`H8+`).
//!
//! Uses local anchor-shift (`\Delta q != \Delta r`) window pinpointing (`LCP`/`LCS` left-normalized gap
//! decomposition) between adjacent 9-mer exon anchors to call and phase non-homopolymer frameshift
//! and in-frame indels without full-read CIGAR dynamic programming.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::find_9mer_in_window;
use crate::phasing::PhasingConfig;
use crate::splicing::{HaplotypeTag, SpliceStrand, classify_intron_motif};
pub use crate::splicing_events::{logistic, logit_clamped, power_iter_svd_vec, solve_ridge_qxq};

/// A natively discovered and haplotype-phased exonic small indel (`1..=15 bp`) or dense MNP (`2..=3 bp`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiscoveredRnaIndel {
    pub chrom_id: u8,
    /// 0-based coordinate of the anchor reference base (`VCF POS - 1`).
    pub pos_0b: u32,
    /// VCF-normalized `REF` allele (e.g. `b"A"` for insertion, `b"ATG"` for 2-bp deletion).
    pub ref_allele: Vec<u8>,
    /// VCF-normalized `ALT` allele (e.g. `b"ACTG"` for 3-bp insertion, `b"A"` for deletion).
    pub alt_allele: Vec<u8>,
    /// Signed length change (`> 0` insertion, `< 0` deletion, `0` dense MNP).
    pub delta_len: i8,
    pub is_frameshift: bool,
    pub ref_count: u32,
    pub alt_count: u32,
    pub depth: u32,
    pub af: f64,
    pub gq: u8,
    pub strand: SpliceStrand,
    pub phase_set_1b: Option<u32>,
    pub alt_on_hap1: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct IndelKey {
    chrom_id: u8,
    pos_0b: u32,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
}

/// Discover, genotype, and phase `1..=15 bp` exonic indels and dense MNPs across oriented long reads.
#[must_use]
pub fn discover_and_phase_rna_indels<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    oriented_reads: &[S],
    alignments: &[Option<LongReadAlignment>],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Vec<DiscoveredRnaIndel> {
    let per_read: Vec<Vec<(IndelKey, SpliceStrand)>> = oriented_reads
        .par_iter()
        .zip(alignments.par_iter())
        .map(|(read, aln_opt)| {
            let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15) else {
                return Vec::new();
            };
            let Some(chr) = index.chroms.get(usize::from(aln.chrom_id)) else {
                return Vec::new();
            };
            let strand = infer_read_tx_strand(chr, aln);
            let mut hits = Vec::new();
            scan_read_indel_windows(chr, read.as_ref(), aln, strand, &mut hits);
            hits
        })
        .collect();

    let mut raw_events: FxHashMap<IndelKey, Vec<(usize, SpliceStrand)>> = FxHashMap::default();
    for (r_idx, hits) in per_read.into_iter().enumerate() {
        for (key, strand) in hits {
            let list = raw_events.entry(key).or_default();
            if list.last().is_none_or(|&(last_r, _)| last_r != r_idx) {
                list.push((r_idx, strand));
            }
        }
    }

    let min_alt = cfg.min_alt_count as usize;
    let mut cands: Vec<(IndelKey, Vec<(usize, SpliceStrand)>)> = raw_events
        .into_iter()
        .filter(|(_, alt_reads)| alt_reads.len() >= min_alt)
        .collect();
    cands.sort_by_key(|(a, _)| (a.chrom_id, a.pos_0b));
    let covs = compute_candidate_coverages(&cands, alignments);
    let mut out: Vec<DiscoveredRnaIndel> = cands
        .into_par_iter()
        .zip(covs)
        .filter_map(|((key, alt_reads), total_cov)| {
            genotype_indel_candidate(key, &alt_reads, total_cov, read_ps_tags, cfg)
        })
        .collect();
    out.sort_by_key(|v| (v.chrom_id, v.pos_0b));
    out
}

fn genotype_indel_candidate(
    key: IndelKey,
    alt_reads: &[(usize, SpliceStrand)],
    total_cov: u32,
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaIndel> {
    let alt_cnt = u32::try_from(alt_reads.len()).unwrap_or(u32::MAX);
    if alt_cnt < cfg.min_alt_count {
        return None;
    }
    let (mut fwd, mut rev) = (0u32, 0u32);
    for &(_, st) in alt_reads {
        fwd += u32::from(st == SpliceStrand::Forward);
        rev += u32::from(st == SpliceStrand::Reverse);
    }
    let strand = match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => SpliceStrand::Forward,
        std::cmp::Ordering::Less => SpliceStrand::Reverse,
        std::cmp::Ordering::Equal => SpliceStrand::Unknown,
    };
    let (h1_alt, h2_alt, ps_opt) = resolve_indel_phase(alt_reads, read_ps_tags);
    let dp = total_cov.max(alt_cnt);
    let ref_cnt = dp.saturating_sub(alt_cnt);
    let af = f64::from(alt_cnt) / f64::from(dp.max(1));
    if dp < cfg.min_depth || !(cfg.min_af..=cfg.max_af).contains(&af) {
        return None;
    }
    let gq = compute_indel_gq(ref_cnt, alt_cnt);
    if gq < 12 {
        return None;
    }
    let delta_i = key.alt_allele.len().cast_signed() - key.ref_allele.len().cast_signed();
    let delta_len = i8::try_from(delta_i).unwrap_or(0);
    let is_frameshift = delta_len != 0 && !delta_len.unsigned_abs().is_multiple_of(3);
    Some(DiscoveredRnaIndel {
        chrom_id: key.chrom_id,
        pos_0b: key.pos_0b,
        ref_allele: key.ref_allele,
        alt_allele: key.alt_allele,
        delta_len,
        is_frameshift,
        ref_count: ref_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af,
        gq,
        strand,
        phase_set_1b: ps_opt,
        alt_on_hap1: h1_alt > h2_alt,
    })
}

fn scan_read_indel_windows(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    strand: SpliceStrand,
    hits: &mut Vec<(IndelKey, SpliceStrand)>,
) {
    let ref_seq = &chr.ref_seq;
    let mut q_cursor = aln.q_start as usize;
    for (s_idx, span) in aln.spans.iter().enumerate() {
        let exon_len = (span.end - span.start) as usize;
        if exon_len < 28 || q_cursor + 20 >= seq.len() {
            q_cursor = (q_cursor + exon_len).min(seq.len());
            continue;
        }
        let Some(mut q_cur) = anchor_start(ref_seq, seq, span.start as usize, q_cursor, s_idx == 0)
        else {
            q_cursor = (q_cursor + exon_len).min(seq.len());
            continue;
        };
        let mut r_cur = span.start as usize;
        let r_end = (span.end as usize).min(ref_seq.len());

        while r_cur + 24 < r_end && q_cur + 24 < seq.len() {
            let Some((r_next, q_next)) =
                find_shifted_next_anchor(ref_seq, seq, r_cur, q_cur, r_end)
            else {
                r_cur += 16;
                q_cur += 16;
                continue;
            };
            record_window_event(
                aln.chrom_id,
                (ref_seq, seq),
                ((r_cur + 9, r_next), (q_cur + 9, q_next)),
                strand,
                hits,
            );
            r_cur = r_next;
            q_cur = q_next;
        }
        q_cursor = (q_cur + (r_end - r_cur)).min(seq.len());
    }
}

fn record_window_event(
    chrom_id: u8,
    (ref_seq, seq): (&[u8], &[u8]),
    ((r_s, r_e), (q_s, q_e)): ((usize, usize), (usize, usize)),
    strand: SpliceStrand,
    hits: &mut Vec<(IndelKey, SpliceStrand)>,
) {
    let key_opt = if r_e.saturating_sub(r_s) == q_e.saturating_sub(q_s) {
        extract_dense_mnp(chrom_id, ref_seq, seq, (r_s, r_e), (q_s, q_e))
    } else {
        extract_normalized_indel(chrom_id, ref_seq, seq, (r_s, r_e), (q_s, q_e))
    };
    if let Some(key) = key_opt {
        hits.push((key, strand));
    }
}

fn find_shifted_next_anchor(
    ref_seq: &[u8],
    seq: &[u8],
    r_cur: usize,
    q_cur: usize,
    r_end: usize,
) -> Option<(usize, usize)> {
    for step in [20usize, 28, 36, 48] {
        let r_target = r_cur + step;
        if r_target + 9 > r_end || q_cur + step + 9 > seq.len() {
            continue;
        }
        let probe = &ref_seq[r_target..r_target + 9];
        let q_expected = q_cur + step;
        if seq[q_expected..q_expected + 9]
            .iter()
            .zip(probe.iter())
            .all(|(a, b)| a.eq_ignore_ascii_case(b))
        {
            return Some((r_target, q_expected));
        }
        for delta in 1..=15usize {
            if q_expected + delta + 9 <= seq.len()
                && seq[q_expected + delta..q_expected + delta + 9]
                    .iter()
                    .zip(probe.iter())
                    .all(|(a, b)| a.eq_ignore_ascii_case(b))
            {
                return Some((r_target, q_expected + delta));
            }
            if q_expected >= delta + q_cur + 9
                && seq[q_expected - delta..q_expected - delta + 9]
                    .iter()
                    .zip(probe.iter())
                    .all(|(a, b)| a.eq_ignore_ascii_case(b))
            {
                return Some((r_target, q_expected - delta));
            }
        }
    }
    None
}

fn extract_normalized_indel(
    chrom_id: u8,
    ref_seq: &[u8],
    seq: &[u8],
    (r_s, r_e): (usize, usize),
    (q_s, q_e): (usize, usize),
) -> Option<IndelKey> {
    if r_e < r_s || q_e < q_s || r_s == 0 {
        return None;
    }
    let r_mid = &ref_seq[r_s..r_e];
    let q_mid = &seq[q_s..q_e];
    let lcs = r_mid
        .iter()
        .rev()
        .zip(q_mid.iter().rev())
        .take_while(|(a, b)| a.eq_ignore_ascii_case(b))
        .count();
    let r_rem = &r_mid[..r_mid.len().saturating_sub(lcs)];
    let q_rem = &q_mid[..q_mid.len().saturating_sub(lcs)];
    let lcp = r_rem
        .iter()
        .zip(q_rem.iter())
        .take_while(|(a, b)| a.eq_ignore_ascii_case(b))
        .count();
    let r_core = &r_rem[lcp..];
    let q_core = &q_rem[lcp..];
    if (!r_core.is_empty() && !q_core.is_empty()) || (r_core.len() + q_core.len() > 15) {
        return None;
    }
    let anchor_pos = r_s + lcp - 1;
    let indel_bases = if r_core.is_empty() { q_core } else { r_core };
    if is_homopolymer_context(ref_seq, anchor_pos, indel_bases) {
        return None;
    }
    let anchor_base = ref_seq[anchor_pos].to_ascii_uppercase();
    let mut ref_allele = vec![anchor_base];
    ref_allele.extend(r_core.iter().map(u8::to_ascii_uppercase));
    let mut alt_allele = vec![anchor_base];
    alt_allele.extend(q_core.iter().map(u8::to_ascii_uppercase));
    #[expect(clippy::cast_possible_truncation, reason = "anchor_pos < 4Gbp")]
    Some(IndelKey {
        chrom_id,
        pos_0b: anchor_pos as u32,
        ref_allele,
        alt_allele,
    })
}

fn extract_dense_mnp(
    chrom_id: u8,
    ref_seq: &[u8],
    seq: &[u8],
    (r_s, r_e): (usize, usize),
    (q_s, q_e): (usize, usize),
) -> Option<IndelKey> {
    if r_e <= r_s || r_e - r_s != q_e - q_s {
        return None;
    }
    let r_mid = &ref_seq[r_s..r_e];
    let q_mid = &seq[q_s..q_e];
    let diffs: Vec<usize> = r_mid
        .iter()
        .zip(q_mid.iter())
        .enumerate()
        .filter_map(|(i, (a, b))| (!a.eq_ignore_ascii_case(b)).then_some(i))
        .collect();
    if !(2..=3).contains(&diffs.len()) {
        return None;
    }
    let first = diffs[0];
    let last = *diffs.last()?;
    if last - first > 3 || first < 2 || last + 2 >= r_mid.len() {
        return None;
    }
    let pos = r_s + first;
    let ref_allele: Vec<u8> = r_mid[first..=last]
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    let alt_allele: Vec<u8> = q_mid[first..=last]
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    #[expect(clippy::cast_possible_truncation, reason = "pos < 4Gbp")]
    Some(IndelKey {
        chrom_id,
        pos_0b: pos as u32,
        ref_allele,
        alt_allele,
    })
}

fn is_homopolymer_context(ref_seq: &[u8], pos: usize, indel_bases: &[u8]) -> bool {
    let Some(&b0) = indel_bases.first() else {
        return true;
    };
    let b_up = b0.to_ascii_uppercase();
    let start = pos.saturating_sub(4);
    let end = (pos + 6).min(ref_seq.len());
    let mut run = 0usize;
    for &c in &ref_seq[start..end] {
        if c.to_ascii_uppercase() == b_up {
            run += 1;
            if run >= 4 {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

fn add_aln_cand_cov(
    cands: &[(IndelKey, Vec<(usize, SpliceStrand)>)],
    aln: &LongReadAlignment,
    acc: &mut [u32],
) {
    for s in &aln.spans {
        let (lo, hi) = (s.start.saturating_add(8), s.end.saturating_sub(8));
        if lo >= hi {
            continue;
        }
        let i0 = cands.partition_point(|(k, _)| (k.chrom_id, k.pos_0b) < (aln.chrom_id, lo));
        for (off, (k, _)) in cands[i0..].iter().enumerate() {
            if k.chrom_id != aln.chrom_id || k.pos_0b >= hi {
                break;
            }
            acc[i0 + off] += 1;
        }
    }
}

fn compute_candidate_coverages(
    cands: &[(IndelKey, Vec<(usize, SpliceStrand)>)],
    alignments: &[Option<LongReadAlignment>],
) -> Vec<u32> {
    if cands.is_empty() {
        return Vec::new();
    }
    let n = cands.len();
    alignments
        .par_iter()
        .fold(
            || vec![0u32; n],
            |mut acc, aln_opt| {
                if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15) {
                    add_aln_cand_cov(cands, aln, &mut acc);
                }
                acc
            },
        )
        .reduce(
            || vec![0u32; n],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b) {
                    *x += y;
                }
                a
            },
        )
}

fn resolve_indel_phase(
    alt_reads: &[(usize, SpliceStrand)],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
) -> (u32, u32, Option<u32>) {
    let mut by_ps: FxHashMap<u32, (u32, u32)> = FxHashMap::default();
    for &(r_idx, _) in alt_reads {
        if let Some(Some((ps, hap))) = read_ps_tags.get(r_idx) {
            let entry = by_ps.entry(*ps).or_insert((0, 0));
            if *hap == HaplotypeTag::AltH1 {
                entry.0 += 1;
            } else if *hap == HaplotypeTag::RefH2 {
                entry.1 += 1;
            }
        }
    }
    let (ps_best, h1, h2) = by_ps
        .into_iter()
        .filter(|&(_, (a, b))| a != b)
        .max_by_key(|&(ps, (a, b))| (a + b, a.abs_diff(b), u32::MAX - ps))
        .map_or((None, 0, 0), |(ps, (a, b))| (Some(ps), a, b));
    (h1, h2, ps_best)
}

fn anchor_start(
    ref_seq: &[u8],
    seq: &[u8],
    r_start: usize,
    q_hint: usize,
    is_first: bool,
) -> Option<usize> {
    let lo = q_hint.saturating_sub(20);
    let hi = q_hint + if is_first { 320 } else { 32 };
    find_9mer_in_window(ref_seq, seq, r_start, (lo, hi))
}

pub(crate) fn infer_read_tx_strand(chr: &IndexedChrom, aln: &LongReadAlignment) -> SpliceStrand {
    for j in &aln.junctions {
        if j.strand != SpliceStrand::Unknown {
            return j.strand;
        }
        let (d, a) = (j.donor_pos as usize, j.acceptor_pos as usize);
        if d + 2 <= chr.ref_seq.len() && a >= 2 && a <= chr.ref_seq.len() {
            let (st, is_can) = classify_intron_motif(
                chr.ref_seq[d],
                chr.ref_seq[d + 1],
                chr.ref_seq[a - 2],
                chr.ref_seq[a - 1],
            );
            if is_can {
                return st;
            }
        }
    }
    SpliceStrand::Unknown
}

pub(crate) fn infer_gtf_site_strand(
    index: &VariantSplicedIndex,
    cid: u8,
    pos: u32,
) -> SpliceStrand {
    let Some(chr) = index.chroms.get(usize::from(cid)) else {
        return SpliceStrand::Unknown;
    };
    let (mut fwd, mut rev) = (0u32, 0u32);
    let lo = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < pos.saturating_sub(502_000));
    let hi_d = pos.saturating_add(2_000);
    for &(d, a, st) in &chr.annotated_donors[lo..] {
        if d > hi_d {
            break;
        }
        if a.saturating_add(2_000) >= pos {
            fwd += u32::from(st == SpliceStrand::Forward);
            rev += u32::from(st == SpliceStrand::Reverse);
        }
    }
    match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => SpliceStrand::Forward,
        std::cmp::Ordering::Less => SpliceStrand::Reverse,
        std::cmp::Ordering::Equal => SpliceStrand::Unknown,
    }
}

/// Compute `ln(Gamma(z))` via the 9-term Lanczos approximation with reflection for `z < 0.5`.
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "Lanczos index fits in f64")]
pub fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if z < 0.5 {
        let pi = std::f64::consts::PI;
        return pi.ln() - (pi * z).sin().abs().ln() - ln_gamma(1.0 - z);
    }
    let x = z - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS[1..].iter().enumerate() {
        sum += c / (x + (i as f64) + 1.0);
    }
    let t = x + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

#[inline]
pub(crate) fn ln_choose(n: u32, k: u32) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma(f64::from(n) + 1.0) - ln_gamma(f64::from(k) + 1.0) - ln_gamma(f64::from(n - k) + 1.0)
}

pub(crate) fn exact_binomial_two_sided_p(k: u32, n: u32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let k_min = k.min(n - k);
    if 2 * k_min == n {
        return 1.0;
    }
    let mut lp = -f64::from(n) * std::f64::consts::LN_2;
    let mut p_tail = lp.exp();
    for x in 0..k_min {
        lp += (f64::from(n - x) / f64::from(x + 1)).ln();
        p_tail += lp.exp();
    }
    (2.0 * p_tail).clamp(0.0, 1.0)
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
pub(crate) fn estimate_beta_binomial_rho(bg_obs: &[(u32, u32, f64)], fallback_rho: f64) -> f64 {
    let default_rho = fallback_rho.clamp(1e-4, 0.5);
    if bg_obs.len() < 3 {
        return default_rho;
    }
    let mut sorted = bg_obs.to_vec();
    sorted.sort_by(|a, b| a.2.total_cmp(&b.2));
    let inliers = if sorted.len() >= 5 {
        &sorted[1..sorted.len() - 1]
    } else {
        &sorted[..]
    };
    let mu = (inliers.iter().map(|&(_, _, j)| j).sum::<f64>() / (inliers.len() as f64))
        .clamp(1e-4, 1.0 - 1e-4);
    let log_likelihood = |rho: f64| -> f64 {
        let theta = (1.0 - rho) / rho;
        let (alpha, beta) = (mu * theta, (1.0 - mu) * theta);
        let base = ln_gamma(theta) - ln_gamma(alpha) - ln_gamma(beta);
        inliers
            .iter()
            .map(|&(k, n, _)| {
                let kc = k.min(n);
                base + ln_gamma(f64::from(kc) + alpha) + ln_gamma(f64::from(n - kc) + beta)
                    - ln_gamma(f64::from(n) + theta)
            })
            .sum()
    };
    let (ln_lo, ln_hi) = (1e-4_f64.ln(), 0.5_f64.ln());
    let mut best_rho = default_rho;
    let mut best_ll = log_likelihood(best_rho);
    for step in 0..=24u8 {
        let frac = f64::from(step) / 24.0;
        let cand = (ln_lo + frac * (ln_hi - ln_lo)).exp();
        let ll = log_likelihood(cand);
        if ll > best_ll {
            best_ll = ll;
            best_rho = cand;
        }
    }
    best_rho.clamp(1e-4, 0.5)
}

/// Compute the exact two-sided Beta-Binomial p-value for `k` successes in `n` trials given `(mu, rho)`.
#[must_use]
pub fn exact_beta_binomial_two_sided_p(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let k_obs = k.min(n);
    let p = mu.clamp(1e-6, 1.0 - 1e-6);
    let r = rho.clamp(1e-5, 0.99);
    let theta = (1.0 - r) / r;
    let (alpha, beta, nf) = (p * theta, (1.0 - p) * theta, f64::from(n));
    let const_term = ln_gamma(theta) - ln_gamma(alpha) - ln_gamma(beta) - ln_gamma(nf + theta);
    let ln_obs = ln_choose(n, k_obs)
        + ln_gamma(f64::from(k_obs) + alpha)
        + ln_gamma(f64::from(n - k_obs) + beta)
        + const_term;
    let tol = 1e-12 + ln_obs.abs() * 1e-9;
    let mut lp = ln_gamma(theta) - ln_gamma(beta) + ln_gamma(nf + beta) - ln_gamma(nf + theta);
    let mut p_sum = 0.0_f64;
    for x in 0..=n {
        if x == k_obs || lp <= ln_obs + tol {
            p_sum += lp.exp();
        }
        if x < n {
            let xf = f64::from(x);
            lp += (((nf - xf) * (xf + alpha)) / ((xf + 1.0) * (nf - 1.0 - xf + beta))).ln();
        }
    }
    p_sum.clamp(0.0, 1.0)
}

fn compute_indel_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let dp = f64::from(ref_cnt + alt_cnt);
    let ll_het = -dp * std::f64::consts::LN_2;
    let e = 0.025_f64;
    let ll_hom_ref = f64::from(ref_cnt) * (1.0 - e).ln() + f64::from(alt_cnt) * e.ln();
    let ll_hom_alt = f64::from(alt_cnt) * (1.0 - e).ln() + f64::from(ref_cnt) * e.ln();
    let delta = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    let phred = (delta * 10.0 / std::f64::consts::LN_10).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped 0..99"
    )]
    {
        (phred as u32).min(99) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quant_diff::CalledVariant;

    #[test]
    fn repeat_indel_is_left_normalized_and_tied_hap_stays_unphased() {
        let ref_seq = b"ACGTACGTAGCTCCATGATGGGTTACGTACGT";
        let seq = b"ACGTACGTAGCTCCATGGGTTACGTACGT";
        let key = extract_normalized_indel(0, ref_seq, seq, (12, 22), (12, 19))
            .expect("repeat deletion must normalize");
        assert_eq!(key.pos_0b, 13);
        assert_eq!(
            (&key.ref_allele[..], &key.alt_allele[..]),
            (&b"CATG"[..], &b"C"[..])
        );

        let alt_reads = [(0usize, SpliceStrand::Unknown), (1, SpliceStrand::Forward)];
        let tags = [
            Some((100, HaplotypeTag::AltH1)),
            Some((100, HaplotypeTag::RefH2)),
        ];
        let indel = genotype_indel_candidate(key, &alt_reads, 6, &tags, &PhasingConfig::default())
            .expect("indel passes genotype thresholds");
        assert_eq!(indel.strand, SpliceStrand::Forward);
        assert_eq!((indel.phase_set_1b, indel.alt_on_hap1), (None, false));
        let called = CalledVariant::from_discovered_indel(&indel);
        assert_eq!(
            (called.genotype.as_str(), called.phase_set_1b),
            ("0/1", None)
        );
    }
}
