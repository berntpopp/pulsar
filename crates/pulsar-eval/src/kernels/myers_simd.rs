//! Tier 1B: 8-read horizontal AVX-512 `u64x8` 192-bit semi-global dual-allele Myers (`vpternlogq`).
#![allow(
    unsafe_code,
    reason = "AVX-512 u64x8 vpternlogq 8-read horizontal 192-bit Myers recurrence"
)]
#![allow(
    clippy::similar_names,
    reason = "standard Myers 1999 VP/VN/HP/HN and lo/hi dual-bitplane notation"
)]

use pulsar_core::realign::{RealignTier, SplicedLocusTemplate};

use crate::kernels::realign_cascade::{BucketReadQuery, BucketVerifyResult};

#[cfg(target_arch = "x86_64")]
const TA: i32 = 0xF0;
#[cfg(target_arch = "x86_64")]
const TB: i32 = 0xCC;
#[cfg(target_arch = "x86_64")]
const TC: i32 = 0xAA;
#[cfg(target_arch = "x86_64")]
const IMM_MATCH_OR_VN: i32 = (!(TA & TB) | TC) & 0xFF; // 0xBF
#[cfg(target_arch = "x86_64")]
const IMM_XOR_OR_X: i32 = (TA ^ TB) | TC; // 0xBE
#[cfg(target_arch = "x86_64")]
const IMM_OR_NOR: i32 = (TA | !(TB | TC)) & 0xFF; // 0xF1

pub(crate) fn run_tier1b_batches(
    tpl: &SplicedLocusTemplate,
    queries: &[BucketReadQuery],
    pending: &[usize],
    band: u8,
    out: &mut [BucketVerifyResult],
) {
    #[cfg(target_arch = "x86_64")]
    let has_avx512 = std::arch::is_x86_feature_detected!("avx512f");

    let mut p = 0usize;
    while p + 8 <= pending.len() {
        #[cfg(target_arch = "x86_64")]
        if has_avx512 {
            let mut batch_q = [queries[pending[p]]; 8];
            for (l, slot) in batch_q.iter_mut().enumerate() {
                *slot = queries[pending[p + l]];
            }
            // SAFETY: `avx512f` support was checked at runtime.
            let dists = unsafe { tier1b_myers192_u64x8_avx512(tpl, &batch_q, band) };
            for (l, &d) in dists.iter().enumerate() {
                let idx = pending[p + l];
                out[idx].edit_distance = d;
                out[idx].tier = if d <= band {
                    RealignTier::Tier1BHorizontalMyers
                } else {
                    RealignTier::Tier2DivergentTail
                };
            }
            p += 8;
            continue;
        }
        for &idx in &pending[p..p + 8] {
            solve_tier1b_scalar(tpl, &queries[idx], band, &mut out[idx]);
        }
        p += 8;
    }
    for &idx in &pending[p..] {
        solve_tier1b_scalar(tpl, &queries[idx], band, &mut out[idx]);
    }
}

pub(crate) fn solve_tier1b_scalar(
    tpl: &SplicedLocusTemplate,
    q: &BucketReadQuery,
    band: u8,
    dst: &mut BucketVerifyResult,
) {
    let d = myers192_scalar_one(tpl, q, band);
    dst.edit_distance = d;
    dst.tier = if d <= band {
        RealignTier::Tier1BHorizontalMyers
    } else {
        RealignTier::Tier2DivergentTail
    };
}

fn myers192_scalar_one(tpl: &SplicedLocusTemplate, q: &BucketReadQuery, band: u8) -> u8 {
    let m = usize::from(q.read.len);
    if m == 0 {
        return 0;
    }
    let b = usize::from(band);
    let delta = usize::from(q.stagger_offset);
    let t_start = delta.saturating_sub(b);
    let t_end = (delta + m + b).min(tpl.valid_len());
    if t_start >= t_end {
        #[expect(clippy::cast_possible_truncation, reason = "m <= 192 fits in u8")]
        return m as u8;
    }

    let mut vp = [u64::MAX; 3];
    let mut vn = [0u64; 3];
    let mut score = m;
    let mut best = m;
    let last_w = (m - 1) >> 6;
    let last_bit = (m - 1) & 63;

    for t_pos in t_start..t_end {
        myers192_scalar_step(
            tpl, q, t_pos, last_w, last_bit, &mut vp, &mut vn, &mut score,
        );
        best = best.min(score);
    }
    #[expect(
        clippy::cast_possible_truncation,
        reason = "best <= m <= 192 fits in u8"
    )]
    let out = best as u8;
    out
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal scalar Myers column step"
)]
fn myers192_scalar_step(
    tpl: &SplicedLocusTemplate,
    q: &BucketReadQuery,
    t_pos: usize,
    last_w: usize,
    last_bit: usize,
    vp: &mut [u64; 3],
    vn: &mut [u64; 3],
    score: &mut usize,
) {
    let tw = t_pos >> 6;
    let tb = t_pos & 63;
    let rl_mask = 0u64.wrapping_sub((tpl.ref_lo[tw] >> tb) & 1);
    let rh_mask = 0u64.wrapping_sub((tpl.ref_hi[tw] >> tb) & 1);
    let al_mask = 0u64.wrapping_sub((tpl.alt_lo[tw] >> tb) & 1);
    let ah_mask = 0u64.wrapping_sub((tpl.alt_hi[tw] >> tb) & 1);
    let tv_mask = 0u64.wrapping_sub((tpl.valid_mask[tw] >> tb) & 1);

    let mut d0 = [0u64; 3];
    let mut hp = [0u64; 3];
    let mut hn = [0u64; 3];
    let mut add_carry = false;

    for w in 0..=last_w {
        let m_ref = !((q.read.seq_lo[w] ^ rl_mask) | (q.read.seq_hi[w] ^ rh_mask));
        let m_alt = !((q.read.seq_lo[w] ^ al_mask) | (q.read.seq_hi[w] ^ ah_mask));
        let x = ((m_ref | m_alt) & (!q.read.n_mask[w]) & tv_mask) | vn[w];
        let (s1, c1) = (x & vp[w]).overflowing_add(vp[w]);
        let (s2, c2) = s1.overflowing_add(u64::from(add_carry));
        add_carry = c1 || c2;
        d0[w] = (s2 ^ vp[w]) | x;
        hn[w] = vp[w] & d0[w];
        hp[w] = vn[w] | !(vp[w] | d0[w]);
    }

    if ((hp[last_w] >> last_bit) & 1) != 0 {
        *score += 1;
    } else if ((hn[last_w] >> last_bit) & 1) != 0 {
        *score -= 1;
    }

    let mut hp_carry = 0u64;
    let mut hn_carry = 0u64;
    for w in 0..=last_w {
        let x_hp = (hp[w] << 1) | hp_carry;
        let x_hn = (hn[w] << 1) | hn_carry;
        hp_carry = hp[w] >> 63;
        hn_carry = hn[w] >> 63;
        vp[w] = x_hn | !(d0[w] | x_hp);
        vn[w] = x_hp & d0[w];
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
#[expect(
    clippy::too_many_lines,
    reason = "single-pass 8-lane 3-word AVX-512 Myers kernel"
)]
unsafe fn tier1b_myers192_u64x8_avx512(
    tpl: &SplicedLocusTemplate,
    batch: &[BucketReadQuery; 8],
    band: u8,
) -> [u8; 8] {
    use core::arch::x86_64::{
        _mm512_add_epi64, _mm512_and_si512, _mm512_cmpeq_epi64_mask, _mm512_cmplt_epu64_mask,
        _mm512_loadu_si512, _mm512_mask_add_epi64, _mm512_mask_cmpeq_epi64_mask,
        _mm512_mask_sub_epi64, _mm512_min_epu64, _mm512_or_si512, _mm512_set1_epi64,
        _mm512_slli_epi64, _mm512_srli_epi64, _mm512_storeu_si512, _mm512_sub_epi64,
        _mm512_ternarylogic_epi64, _mm512_xor_si512,
    };

    let b = usize::from(band);
    let mut t_starts = [0usize; 8];
    let mut t_lens = [0usize; 8];
    let mut max_steps = 0usize;
    let mut scores_init = [0u64; 8];
    let mut last_masks = [[0u64; 8]; 3];

    for l in 0..8 {
        let m = usize::from(batch[l].read.len);
        scores_init[l] = m as u64;
        let d = usize::from(batch[l].stagger_offset);
        let ts = d.saturating_sub(b);
        let te = (d + m + b).min(tpl.valid_len());
        t_starts[l] = ts;
        t_lens[l] = te.saturating_sub(ts);
        max_steps = max_steps.max(t_lens[l]);
        if m > 0 {
            last_masks[(m - 1) >> 6][l] = 1u64 << ((m - 1) & 63);
        }
    }

    let load8 = |arr: &[u64; 8]| {
        // SAFETY: `arr` is 64 bytes on stack.
        unsafe { _mm512_loadu_si512(arr.as_ptr().cast()) }
    };

    let mut q_lo = [_mm512_set1_epi64(0); 3];
    let mut q_hi = [_mm512_set1_epi64(0); 3];
    let mut q_lq = [_mm512_set1_epi64(0); 3];
    let mut v_last_mask = [_mm512_set1_epi64(0); 3];
    for w in 0..3 {
        let mut ql = [0u64; 8];
        let mut qh = [0u64; 8];
        let mut lq = [0u64; 8];
        for l in 0..8 {
            ql[l] = batch[l].read.seq_lo[w];
            qh[l] = batch[l].read.seq_hi[w];
            lq[l] = batch[l].read.n_mask[w];
        }
        q_lo[w] = load8(&ql);
        q_hi[w] = load8(&qh);
        q_lq[w] = load8(&lq);
        v_last_mask[w] = load8(&last_masks[w]);
    }

    let v_zero = _mm512_set1_epi64(0);
    let v_one = _mm512_set1_epi64(1);
    let mut vp = [_mm512_set1_epi64(-1); 3];
    let mut vn = [v_zero; 3];
    let mut v_score = load8(&scores_init);
    let mut v_best = v_score;

    for step in 0..max_steps {
        let mut active_mask: u8 = 0;
        let mut rl_arr = [0u64; 8];
        let mut rh_arr = [0u64; 8];
        let mut al_arr = [0u64; 8];
        let mut ah_arr = [0u64; 8];
        let mut tl_arr = [0u64; 8];
        for l in 0..8 {
            if step < t_lens[l] && scores_init[l] > 0 {
                active_mask |= 1u8 << l;
                let tp = t_starts[l] + step;
                let tw = tp >> 6;
                let tb = tp & 63;
                rl_arr[l] = 0u64.wrapping_sub((tpl.ref_lo[tw] >> tb) & 1);
                rh_arr[l] = 0u64.wrapping_sub((tpl.ref_hi[tw] >> tb) & 1);
                al_arr[l] = 0u64.wrapping_sub((tpl.alt_lo[tw] >> tb) & 1);
                ah_arr[l] = 0u64.wrapping_sub((tpl.alt_hi[tw] >> tb) & 1);
                tl_arr[l] = 0u64.wrapping_sub(((tpl.valid_mask[tw] >> tb) & 1) ^ 1);
            }
        }
        let v_rl = load8(&rl_arr);
        let v_rh = load8(&rh_arr);
        let v_al = load8(&al_arr);
        let v_ah = load8(&ah_arr);
        let v_tl = load8(&tl_arr);

        let mut d0 = [v_zero; 3];
        let mut hp = [v_zero; 3];
        let mut hn = [v_zero; 3];
        let mut carry_mask: u8 = 0;

        for w in 0..3 {
            let v_inv = _mm512_or_si512(q_lq[w], v_tl);
            let diff_r = _mm512_or_si512(
                _mm512_or_si512(
                    _mm512_xor_si512(q_lo[w], v_rl),
                    _mm512_xor_si512(q_hi[w], v_rh),
                ),
                v_inv,
            );
            let diff_a = _mm512_or_si512(
                _mm512_or_si512(
                    _mm512_xor_si512(q_lo[w], v_al),
                    _mm512_xor_si512(q_hi[w], v_ah),
                ),
                v_inv,
            );
            let x = _mm512_ternarylogic_epi64(diff_r, diff_a, vn[w], IMM_MATCH_OR_VN);
            let and_xv = _mm512_and_si512(x, vp[w]);
            let s1 = _mm512_add_epi64(and_xv, vp[w]);
            let c1 = _mm512_cmplt_epu64_mask(s1, vp[w]);
            let s2 = _mm512_mask_add_epi64(s1, carry_mask, s1, v_one);
            let c2 = _mm512_mask_cmpeq_epi64_mask(carry_mask, s2, v_zero);
            carry_mask = c1 | c2;

            d0[w] = _mm512_ternarylogic_epi64(s2, vp[w], x, IMM_XOR_OR_X);
            hn[w] = _mm512_and_si512(vp[w], d0[w]);
            hp[w] = _mm512_ternarylogic_epi64(vn[w], vp[w], d0[w], IMM_OR_NOR);
        }

        let mut inc_mask: u8 = 0;
        let mut dec_mask: u8 = 0;
        for w in 0..3 {
            inc_mask |= !_mm512_cmpeq_epi64_mask(_mm512_and_si512(hp[w], v_last_mask[w]), v_zero);
            dec_mask |= !_mm512_cmpeq_epi64_mask(_mm512_and_si512(hn[w], v_last_mask[w]), v_zero);
        }
        inc_mask &= active_mask;
        dec_mask &= active_mask & !inc_mask;
        v_score = _mm512_mask_add_epi64(v_score, inc_mask, v_score, v_one);
        v_score = _mm512_mask_sub_epi64(v_score, dec_mask, v_score, v_one);
        let cand_best = _mm512_mask_add_epi64(
            _mm512_sub_epi64(v_best, v_zero),
            active_mask,
            v_score,
            v_zero,
        );
        v_best = _mm512_min_epu64(v_best, cand_best);

        let mut hp_c = v_zero;
        let mut hn_c = v_zero;
        for w in 0..3 {
            let x_hp = _mm512_or_si512(_mm512_slli_epi64(hp[w], 1), hp_c);
            let x_hn = _mm512_or_si512(_mm512_slli_epi64(hn[w], 1), hn_c);
            hp_c = _mm512_srli_epi64(hp[w], 63);
            hn_c = _mm512_srli_epi64(hn[w], 63);
            let next_vp = _mm512_ternarylogic_epi64(x_hn, d0[w], x_hp, IMM_OR_NOR);
            let next_vn = _mm512_and_si512(x_hp, d0[w]);
            vp[w] = _mm512_mask_add_epi64(vp[w], active_mask, next_vp, v_zero);
            vn[w] = _mm512_mask_add_epi64(vn[w], active_mask, next_vn, v_zero);
        }
    }

    let mut best_arr = [0u64; 8];
    // SAFETY: `best_arr` is 64 bytes on stack.
    unsafe { _mm512_storeu_si512(best_arr.as_mut_ptr().cast(), v_best) };
    let mut res = [0u8; 8];
    for (dst, &val) in res.iter_mut().zip(&best_arr) {
        #[expect(clippy::cast_possible_truncation, reason = "val <= 192 fits in u8")]
        {
            *dst = val as u8;
        }
    }
    res
}
