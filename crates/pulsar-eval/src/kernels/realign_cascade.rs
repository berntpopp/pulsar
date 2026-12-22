//! Horizontal 3-tier abridged verification cascade over a bucket of reads (`H3`) and its scalar DP oracle.

use pulsar_core::realign::{RealignTier, SplicedLocusTemplate};
use pulsar_core::seq::PackedRead2Bit;

use crate::kernels::{myers_simd, tier0_simd};

/// Bucketed read paired with its anchor-derived 5' stagger offset on `SplicedLocusTemplate`.
#[derive(Debug, Clone, Copy)]
pub struct BucketReadQuery {
    /// Dual-bitplane packed query read (`<= 192` bp).
    pub read: PackedRead2Bit,
    /// Expected 0-based start offset on `SplicedLocusTemplate`.
    pub stagger_offset: u16,
}

/// Verification outcome for a single bucketed read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BucketVerifyResult {
    /// Non-VCF edit distance (`0` at both Ref and known VCF SNP alleles).
    pub edit_distance: u8,
    /// Count of known VCF ALT-allele bases observed (recorded on Tier-0 direct hits).
    pub vcf_alt_matches: u8,
    /// Cascade tier that solved this read.
    pub tier: RealignTier,
}

/// Run PULSAR's 3-tier horizontal Zen 5 AVX-512 abridged verification cascade over a bucket.
#[must_use]
pub fn verify_bucket_cascade(
    tpl: &SplicedLocusTemplate,
    queries: &[BucketReadQuery],
    max_tier0_subs: u8,
    band: u8,
) -> Vec<BucketVerifyResult> {
    let mut out = vec![
        BucketVerifyResult {
            edit_distance: u8::MAX,
            vcf_alt_matches: 0,
            tier: RealignTier::Tier2DivergentTail,
        };
        queries.len()
    ];
    tier0_simd::run_tier0_batches(tpl, queries, max_tier0_subs, &mut out);
    let pending = tier0_simd::run_tier1a_pending(tpl, queries, band, &mut out);
    myers_simd::run_tier1b_batches(tpl, queries, &pending, band, &mut out);
    out
}

/// Zero-allocation stack verification of a single candidate [`BucketReadQuery`].
#[inline]
#[must_use]
pub fn verify_single_query(
    tpl: &SplicedLocusTemplate,
    query: &BucketReadQuery,
    max_tier0_subs: u8,
    band: u8,
) -> BucketVerifyResult {
    let mut res = BucketVerifyResult {
        edit_distance: u8::MAX,
        vcf_alt_matches: 0,
        tier: RealignTier::Tier2DivergentTail,
    };
    tier0_simd::tier0_scalar_one(tpl, query, max_tier0_subs, &mut res);
    if res.edit_distance != u8::MAX {
        return res;
    }
    if let Some(d) = tier0_simd::try_tier1a_microwfa_k3(tpl, query, band) {
        res.edit_distance = d;
        res.tier = RealignTier::Tier1AMicroWfa;
        return res;
    }
    myers_simd::solve_tier1b_scalar(tpl, query, band, &mut res);
    res
}

/// Exact scalar semi-global dual-allele DP oracle over `tpl[delta - band .. delta + m + band)` (Smoke Test 3).
#[must_use]
pub fn verify_read_banded_edit_oracle(
    tpl: &SplicedLocusTemplate,
    query: &BucketReadQuery,
    band: u8,
) -> u8 {
    let m = usize::from(query.read.len);
    if m == 0 {
        return 0;
    }
    let delta = usize::from(query.stagger_offset);
    let b = usize::from(band);
    let t_start = delta.saturating_sub(b);
    let t_end = (delta + m + b).min(tpl.valid_len());
    if t_start >= t_end {
        #[expect(clippy::cast_possible_truncation, reason = "m <= 192 fits in u8")]
        return m as u8;
    }

    let mut prev: Vec<u16> = (0..=u16::from(query.read.len)).collect();
    let mut curr = vec![0u16; m + 1];
    let mut best = prev[m];

    for t_pos in t_start..t_end {
        curr[0] = 0; // Free leading gap inside `[delta - band .. delta + m + band)`
        for i in 1..=m {
            let qi = i - 1;
            let q_valid = ((query.read.n_mask[qi >> 6] >> (qi & 63)) & 1) == 0;
            let q_lo = (query.read.seq_lo[qi >> 6] >> (qi & 63)) & 1;
            let q_hi = (query.read.seq_hi[qi >> 6] >> (qi & 63)) & 1;
            let sub_cost = u16::from(!q_valid || !tpl.matches_at(t_pos, q_lo, q_hi));
            let diag = prev[i - 1] + sub_cost;
            let up = curr[i - 1] + 1;
            let left = prev[i] + 1;
            curr[i] = diag.min(up).min(left);
        }
        best = best.min(curr[m]);
        core::mem::swap(&mut prev, &mut curr);
    }
    #[expect(
        clippy::cast_possible_truncation,
        reason = "best <= m <= 192 fits in u8"
    )]
    let out = best as u8;
    out
}
