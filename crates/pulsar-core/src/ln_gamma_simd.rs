//! AVX2 4-lane `f64` [`crate::stats::ln_gamma`] and beta-binomial log-likelihood loops.
//!
//! No FMA: every operation mirrors [`super::ln_lanes`] and [`crate::stats::ln_gamma`] in exact
//! IEEE-754 order so results are 0-ULP bit-identical to the scalar reference on every x86-64 CPU.
#![allow(
    unsafe_code,
    reason = "AVX2 4-lane f64 ln_gamma and beta-binomial log-likelihood"
)]

use core::arch::x86_64::{
    __m256d, _CMP_LT_OQ, _mm256_add_epi64, _mm256_add_pd, _mm256_and_si256, _mm256_blendv_pd,
    _mm256_castpd_si256, _mm256_castsi256_pd, _mm256_cmp_pd, _mm256_div_pd, _mm256_loadu_pd,
    _mm256_movemask_pd, _mm256_mul_pd, _mm256_or_si256, _mm256_set1_epi64x, _mm256_set1_pd,
    _mm256_slli_epi64, _mm256_srli_epi64, _mm256_storeu_pd, _mm256_sub_pd,
};

use super::BbCell;
use crate::fmath;
use crate::stats::LANCZOS;

/// Range-reduce positive normal `x` into `(dk, f)` with `1 + f in [sqrt(2)/2, sqrt(2))`.
#[target_feature(enable = "avx2")]
fn ln_range_reduce(x: __m256d) -> (__m256d, __m256d) {
    const SHIFT: i64 = 0x3ff0_0000 - 0x3fe6_a09e;
    let bits = _mm256_castpd_si256(x);
    let high = _mm256_add_epi64(_mm256_srli_epi64::<32>(bits), _mm256_set1_epi64x(SHIFT));
    let exp_bits = _mm256_or_si256(
        _mm256_set1_epi64x(0x4330_0000_0000_0000),
        _mm256_srli_epi64::<20>(high),
    );
    let dk = _mm256_sub_pd(
        _mm256_sub_pd(
            _mm256_castsi256_pd(exp_bits),
            _mm256_set1_pd(4_503_599_627_370_496.0),
        ),
        _mm256_set1_pd(1023.0),
    );
    let mantissa = _mm256_add_epi64(
        _mm256_and_si256(high, _mm256_set1_epi64x(0x000f_ffff)),
        _mm256_set1_epi64x(0x3fe6_a09e),
    );
    let frac_bits = _mm256_or_si256(
        _mm256_slli_epi64::<32>(mantissa),
        _mm256_and_si256(bits, _mm256_set1_epi64x(0xffff_ffff)),
    );
    let frac = _mm256_sub_pd(_mm256_castsi256_pd(frac_bits), _mm256_set1_pd(1.0));
    (dk, frac)
}

/// `ln(x)` on 4 positive normal `f64` lanes (exact arithmetic of `super::ln_lanes` / `libm::log`).
#[target_feature(enable = "avx2")]
#[expect(
    clippy::many_single_char_names,
    reason = "names of the published formula"
)]
fn ln_vec(x: __m256d) -> __m256d {
    let (dk, f) = ln_range_reduce(x);
    let half_sq = _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(0.5), f), f);
    let s = _mm256_div_pd(f, _mm256_add_pd(_mm256_set1_pd(2.0), f));
    let z = _mm256_mul_pd(s, s);
    let w = _mm256_mul_pd(z, z);
    let even = _mm256_mul_pd(
        w,
        _mm256_add_pd(
            _mm256_set1_pd(3.999_999_999_940_942e-1),
            _mm256_mul_pd(
                w,
                _mm256_add_pd(
                    _mm256_set1_pd(2.222_219_843_214_978_4e-1),
                    _mm256_mul_pd(w, _mm256_set1_pd(1.531_383_769_920_937_3e-1)),
                ),
            ),
        ),
    );
    let odd = _mm256_mul_pd(
        z,
        _mm256_add_pd(
            _mm256_set1_pd(6.666_666_666_666_735e-1),
            _mm256_mul_pd(
                w,
                _mm256_add_pd(
                    _mm256_set1_pd(2.857_142_874_366_239e-1),
                    _mm256_mul_pd(
                        w,
                        _mm256_add_pd(
                            _mm256_set1_pd(1.818_357_216_161_805e-1),
                            _mm256_mul_pd(w, _mm256_set1_pd(1.479_819_860_511_658_6e-1)),
                        ),
                    ),
                ),
            ),
        ),
    );
    let poly = _mm256_mul_pd(s, _mm256_add_pd(half_sq, _mm256_add_pd(odd, even)));
    let lo = _mm256_add_pd(
        poly,
        _mm256_mul_pd(dk, _mm256_set1_pd(1.908_214_929_270_587_7e-10)),
    );
    let hi = _mm256_add_pd(_mm256_sub_pd(lo, half_sq), f);
    _mm256_add_pd(
        hi,
        _mm256_mul_pd(dk, _mm256_set1_pd(6.931_471_803_691_238e-1)),
    )
}

/// `ln_gamma` for 4 lanes `>= 0.5`.
#[target_feature(enable = "avx2")]
#[expect(clippy::cast_precision_loss, reason = "Lanczos index fits in f64")]
fn lanczos_vec(z: __m256d, half_ln_tau: __m256d) -> __m256d {
    let one = _mm256_set1_pd(1.0);
    let x = _mm256_sub_pd(z, one);
    let t = _mm256_add_pd(x, _mm256_set1_pd(7.5));
    let mut sum = _mm256_set1_pd(LANCZOS[0]);
    for (i, &c) in LANCZOS[1..].iter().enumerate() {
        let denom = _mm256_add_pd(_mm256_add_pd(x, _mm256_set1_pd(i as f64)), one);
        sum = _mm256_add_pd(sum, _mm256_div_pd(_mm256_set1_pd(c), denom));
    }
    let ln_t = ln_vec(t);
    let ln_sum = ln_vec(sum);
    let x_half = _mm256_add_pd(x, _mm256_set1_pd(0.5));
    let head = _mm256_add_pd(half_ln_tau, _mm256_mul_pd(x_half, ln_t));
    _mm256_add_pd(_mm256_sub_pd(head, t), ln_sum)
}

/// `ln_gamma` of 4 positive lanes (reflection below `0.5` matching [`crate::stats::ln_gamma`]).
#[target_feature(enable = "avx2")]
fn ln_gamma_vec(z: __m256d, half_ln_tau: __m256d) -> __m256d {
    let mask = _mm256_cmp_pd::<_CMP_LT_OQ>(z, _mm256_set1_pd(0.5));
    if _mm256_movemask_pd(mask) == 0 {
        return lanczos_vec(z, half_ln_tau);
    }
    let arg = _mm256_blendv_pd(z, _mm256_sub_pd(_mm256_set1_pd(1.0), z), mask);
    let raw = lanczos_vec(arg, half_ln_tau);
    let (mut out, mut zv) = ([0.0; 4], [0.0; 4]);
    // SAFETY: `out` is a 4-element `f64` array (32 bytes).
    unsafe { _mm256_storeu_pd(out.as_mut_ptr(), raw) };
    // SAFETY: `zv` is a 4-element `f64` array (32 bytes).
    unsafe { _mm256_storeu_pd(zv.as_mut_ptr(), z) };
    let pi = std::f64::consts::PI;
    for (o, &v) in out.iter_mut().zip(&zv) {
        if v < 0.5 {
            *o = fmath::ln(pi) - fmath::ln(fmath::sin(pi * v).abs()) - *o;
        }
    }
    // SAFETY: `out` is a 4-element `f64` array (32 bytes).
    unsafe { _mm256_loadu_pd(out.as_ptr()) }
}

/// Load a 4-element `f64` array into a `__m256d`.
#[target_feature(enable = "avx2")]
fn load4(v: &[f64; 4]) -> __m256d {
    // SAFETY: `v` is a 4-element `f64` array (32 bytes).
    unsafe { _mm256_loadu_pd(v.as_ptr()) }
}

/// Store a `__m256d` into a 4-element `f64` array.
#[target_feature(enable = "avx2")]
fn store4(v: __m256d) -> [f64; 4] {
    let mut out = [0.0; 4];
    // SAFETY: `out` is a 4-element `f64` array (32 bytes).
    unsafe { _mm256_storeu_pd(out.as_mut_ptr(), v) };
    out
}

/// Runtime-dispatched AVX2 4-lane [`crate::stats::ln_gamma`] (`None` when AVX2 is absent).
#[inline]
pub(super) fn try_ln_gamma_4(z: [f64; 4]) -> Option<[f64; 4]> {
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified via `is_x86_feature_detected!`.
        return Some(unsafe { ln_gamma_4(z) });
    }
    None
}

/// Runtime-dispatched AVX2 [`super::bb_cell_lls`]; returns `false` when AVX2 is absent.
#[inline]
pub(super) fn try_bb_cell_lls(
    cells: &[BbCell],
    t: f64,
    lg_t: f64,
    sink: &mut impl FnMut(f64),
) -> bool {
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified via `is_x86_feature_detected!`.
        unsafe { bb_cell_lls_avx2(cells, t, lg_t, sink) };
        return true;
    }
    false
}

/// Runtime-dispatched AVX2 [`super::add_bb_lls`] (`None` when AVX2 is absent).
#[inline]
pub(super) fn try_add_bb_lls(
    sum: f64,
    cells: &[(f64, f64)],
    shape: (f64, f64),
    tb: (f64, f64),
) -> Option<f64> {
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `avx2` support was verified via `is_x86_feature_detected!`.
        return Some(unsafe { add_bb_lls_avx2(sum, cells, shape, tb) });
    }
    None
}

/// AVX2 4-lane [`crate::stats::ln_gamma`] over positive normal `f64` values.
#[target_feature(enable = "avx2")]
fn ln_gamma_4(z: [f64; 4]) -> [f64; 4] {
    let half_ln_tau = _mm256_set1_pd(0.5 * fmath::ln(2.0 * std::f64::consts::PI));
    store4(ln_gamma_vec(load4(&z), half_ln_tau))
}

/// Evaluate 4 `(k, n, mu)` cells at `t` in AVX2 registers, exact order of `super::cell_ll`.
#[target_feature(enable = "avx2")]
fn bb_quad_lls(
    quad: &[BbCell; 4],
    t_v: __m256d,
    lg_t_v: __m256d,
    half_ln_tau: __m256d,
) -> [f64; 4] {
    let kv = load4(&[quad[0].0, quad[1].0, quad[2].0, quad[3].0]);
    let nv = load4(&[quad[0].1, quad[1].1, quad[2].1, quad[3].1]);
    let mu = load4(&[quad[0].2, quad[1].2, quad[2].2, quad[3].2]);
    let alpha = _mm256_mul_pd(mu, t_v);
    let beta = _mm256_mul_pd(_mm256_sub_pd(_mm256_set1_pd(1.0), mu), t_v);
    let hits_a = ln_gamma_vec(_mm256_add_pd(kv, alpha), half_ln_tau);
    let prior_a = ln_gamma_vec(alpha, half_ln_tau);
    let miss_b = ln_gamma_vec(_mm256_add_pd(_mm256_sub_pd(nv, kv), beta), half_ln_tau);
    let prior_b = ln_gamma_vec(beta, half_ln_tau);
    let total = ln_gamma_vec(_mm256_add_pd(nv, t_v), half_ln_tau);
    let d1 = _mm256_sub_pd(hits_a, prior_a);
    let d2 = _mm256_sub_pd(_mm256_add_pd(d1, miss_b), prior_b);
    let ll = _mm256_sub_pd(_mm256_add_pd(d2, lg_t_v), total);
    store4(ll)
}

/// AVX2 [`super::bb_cell_lls`]: handles all quads and any `1..=3` tail via padded 4-lane vector.
#[target_feature(enable = "avx2")]
pub(super) fn bb_cell_lls_avx2(cells: &[BbCell], t: f64, lg_t: f64, sink: &mut impl FnMut(f64)) {
    let half_ln_tau = _mm256_set1_pd(0.5 * fmath::ln(2.0 * std::f64::consts::PI));
    let (t_v, lg_t_v) = (_mm256_set1_pd(t), _mm256_set1_pd(lg_t));
    let (quads, rest) = cells.as_chunks::<4>();
    for quad in quads {
        for v in bb_quad_lls(quad, t_v, lg_t_v, half_ln_tau) {
            sink(v);
        }
    }
    if !rest.is_empty() {
        let mut pad = [rest[0]; 4];
        pad[..rest.len()].copy_from_slice(rest);
        for v in &bb_quad_lls(&pad, t_v, lg_t_v, half_ln_tau)[..rest.len()] {
            sink(*v);
        }
    }
}

/// AVX2 [`super::add_bb_lls`]: handles all quads and any `1..=3` tail via padded 4-lane vector.
#[target_feature(enable = "avx2")]
pub(super) fn add_bb_lls_avx2(
    mut sum: f64,
    cells: &[(f64, f64)],
    (alpha, beta): (f64, f64),
    (theta, base): (f64, f64),
) -> f64 {
    let half_ln_tau = _mm256_set1_pd(0.5 * fmath::ln(2.0 * std::f64::consts::PI));
    let (a_v, b_v, t_v, base_v) = (
        _mm256_set1_pd(alpha),
        _mm256_set1_pd(beta),
        _mm256_set1_pd(theta),
        _mm256_set1_pd(base),
    );
    let eval = |quad: &[(f64, f64); 4]| {
        let kv = load4(&[quad[0].0, quad[1].0, quad[2].0, quad[3].0]);
        let nv = load4(&[quad[0].1, quad[1].1, quad[2].1, quad[3].1]);
        let hits_a = ln_gamma_vec(_mm256_add_pd(kv, a_v), half_ln_tau);
        let miss_b = ln_gamma_vec(_mm256_add_pd(_mm256_sub_pd(nv, kv), b_v), half_ln_tau);
        let total = ln_gamma_vec(_mm256_add_pd(nv, t_v), half_ln_tau);
        store4(_mm256_sub_pd(
            _mm256_add_pd(_mm256_add_pd(base_v, hits_a), miss_b),
            total,
        ))
    };
    let (quads, rest) = cells.as_chunks::<4>();
    for quad in quads {
        for v in eval(quad) {
            sum += v;
        }
    }
    if !rest.is_empty() {
        let mut pad = [rest[0]; 4];
        pad[..rest.len()].copy_from_slice(rest);
        for &v in &eval(&pad)[..rest.len()] {
            sum += v;
        }
    }
    sum
}
