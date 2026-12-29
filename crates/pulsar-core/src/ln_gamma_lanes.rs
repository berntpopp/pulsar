//! [`crate::stats::ln_gamma`] on four lanes: the same operations in the same order as the scalar
//! function (Lanczos sum, then the `libm` crate's `log`: `FreeBSD` msun range reduction and
//! polynomial), no FMA, so every lane is bit-identical to the scalar result on every CPU.
//! Safe code only: plain lane loops the compiler vectorises for the baseline target.

use crate::fmath;
use crate::stats::{LANCZOS, ln_gamma};

const LANES: usize = 4;
type Lanes = [f64; LANES];

/// One beta-binomial observation: successes `k`, trials `n`, mean `mu`.
pub(crate) type BbCell = (f64, f64, f64);

/// `ln(x)` for positive normal `x` (the arithmetic of `libm::log`).
#[inline]
#[expect(
    clippy::many_single_char_names,
    reason = "names of the published formula"
)]
fn ln_lanes(x: Lanes) -> Lanes {
    // Adding this to the high word moves the mantissa into [sqrt(2)/2, sqrt(2)).
    const SHIFT: u64 = 0x3ff0_0000 - 0x3fe6_a09e;
    let (mut dk, mut frac, mut out) = ([0.0; LANES], [0.0; LANES], [0.0; LANES]);
    for i in 0..LANES {
        let bits = x[i].to_bits();
        let high = (bits >> 32) + SHIFT;
        // The biased exponent as f64, by placing it in the mantissa of 2^52.
        dk[i] =
            f64::from_bits(0x4330_0000_0000_0000 | (high >> 20)) - 4_503_599_627_370_496.0 - 1023.0;
        let mantissa = (high & 0x000f_ffff) + 0x3fe6_a09e;
        frac[i] = f64::from_bits((mantissa << 32) | (bits & 0xffff_ffff)) - 1.0;
    }
    for i in 0..LANES {
        let f = frac[i];
        let half_sq = 0.5 * f * f;
        let s = f / (2.0 + f);
        let z = s * s;
        let w = z * z;
        let even = w
            * (3.999_999_999_940_942e-1
                + w * (2.222_219_843_214_978_4e-1 + w * 1.531_383_769_920_937_3e-1));
        let odd = z
            * (6.666_666_666_666_735e-1
                + w * (2.857_142_874_366_239e-1
                    + w * (1.818_357_216_161_805e-1 + w * 1.479_819_860_511_658_6e-1)));
        out[i] = s * (half_sq + (odd + even)) + dk[i] * 1.908_214_929_270_587_7e-10 - half_sq
            + f
            + dk[i] * 6.931_471_803_691_238e-1;
    }
    out
}

/// `ln_gamma` for lanes `>= 0.5`.
#[inline]
fn lanczos_lanes(z: Lanes) -> Lanes {
    let (mut x, mut t, mut sum) = ([0.0; LANES], [0.0; LANES], [LANCZOS[0]; LANES]);
    for i in 0..LANES {
        x[i] = z[i] - 1.0;
        t[i] = x[i] + 7.5;
    }
    let mut idx = 0.0;
    for c in &LANCZOS[1..] {
        for i in 0..LANES {
            sum[i] += c / (x[i] + idx + 1.0);
        }
        idx += 1.0;
    }
    let (ln_t, ln_sum) = (ln_lanes(t), ln_lanes(sum));
    let half_ln_tau = 0.5 * fmath::ln(2.0 * std::f64::consts::PI);
    let mut out = [0.0; LANES];
    for i in 0..LANES {
        out[i] = half_ln_tau + (x[i] + 0.5) * ln_t[i] - t[i] + ln_sum[i];
    }
    out
}

/// `ln_gamma` of four positive lanes (reflection below `0.5`, as in the scalar function).
#[inline]
fn ln_gamma_lanes(z: Lanes) -> Lanes {
    let mut arg = z;
    let mut reflect = false;
    for a in &mut arg {
        if *a < 0.5 {
            *a = 1.0 - *a;
            reflect = true;
        }
    }
    let mut out = lanczos_lanes(arg);
    if reflect {
        let pi = std::f64::consts::PI;
        for (o, &v) in out.iter_mut().zip(&z) {
            if v < 0.5 {
                *o = fmath::ln(pi) - fmath::ln(fmath::sin(pi * v).abs()) - *o;
            }
        }
    }
    out
}

/// Beta-binomial log-likelihood (no `ln C(n, k)`) of one observation, scalar reference.
fn cell_ll(&(k, n, mu): &BbCell, t: f64, lg_t: f64) -> f64 {
    let shape = (mu * t, (1.0 - mu) * t);
    ln_gamma(k + shape.0) - ln_gamma(shape.0) + ln_gamma(n - k + shape.1) - ln_gamma(shape.1) + lg_t
        - ln_gamma(n + t)
}

/// Calls `sink` with the beta-binomial log-likelihood (no `ln C(n, k)`) of each cell in order, at
/// `t = (1 - rho) / rho`; bit-identical to the scalar expression on every CPU.
pub(crate) fn bb_cell_lls(cells: &[BbCell], t: f64, mut sink: impl FnMut(f64)) {
    let lg_t = ln_gamma(t);
    let (quads, rest) = cells.as_chunks::<LANES>();
    for q in quads {
        let (a, b) = (q.map(|c| c.2 * t), q.map(|c| (1.0 - c.2) * t));
        let (mut ka, mut kb, mut nt) = ([0.0; LANES], [0.0; LANES], [0.0; LANES]);
        for i in 0..LANES {
            ka[i] = q[i].0 + a[i];
            kb[i] = q[i].1 - q[i].0 + b[i];
            nt[i] = q[i].1 + t;
        }
        let (hits_a, prior_a) = (ln_gamma_lanes(ka), ln_gamma_lanes(a));
        let (miss_b, prior_b) = (ln_gamma_lanes(kb), ln_gamma_lanes(b));
        let total = ln_gamma_lanes(nt);
        for i in 0..LANES {
            sink(hits_a[i] - prior_a[i] + miss_b[i] - prior_b[i] + lg_t - total[i]);
        }
    }
    for c in rest {
        sink(cell_ll(c, t, lg_t));
    }
}

/// `sum` plus the beta-binomial log-likelihood (no `ln C(n, k)`) at shapes `(a, b)` of each `(k, n)`
/// cell, added in order; bit-identical to the scalar loop.
pub(crate) fn add_bb_lls(mut sum: f64, cells: &[(f64, f64)], (a, b): (f64, f64), t: f64) -> f64 {
    let base = ln_gamma(t) - ln_gamma(a) - ln_gamma(b);
    let (quads, rest) = cells.as_chunks::<LANES>();
    for q in quads {
        let hits_a = ln_gamma_lanes(q.map(|c| c.0 + a));
        let miss_b = ln_gamma_lanes(q.map(|c| c.1 - c.0 + b));
        let total = ln_gamma_lanes(q.map(|c| c.1 + t));
        for i in 0..LANES {
            sum += base + hits_a[i] + miss_b[i] - total[i];
        }
    }
    for &(k, n) in rest {
        sum += base + ln_gamma(k + a) + ln_gamma(n - k + b) - ln_gamma(n + t);
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lanes_match_scalar_ln_gamma_bits() {
        let mut z = 1e-6;
        while z < 1e9 {
            let v = [z, z * 1.013_7, z * 1.027_1, z * 1.041_1];
            for (got, x) in ln_gamma_lanes(v).iter().zip(v) {
                assert_eq!(got.to_bits(), ln_gamma(x).to_bits(), "{x}");
            }
            z *= 1.000_73;
        }
        let ints = [0.5, 1.0, 2.0, 0.499_999_999_999_999_94];
        for (got, x) in ln_gamma_lanes(ints).iter().zip(ints) {
            assert_eq!(got.to_bits(), ln_gamma(x).to_bits(), "{x}");
        }
    }

    #[test]
    fn lane_likelihoods_match_the_scalar_reference_bits() {
        let mut cells = Vec::new();
        for i in 0..203_u32 {
            let n = f64::from(1 + (i * 37) % 900);
            let k = (n * f64::from(i % 11) / 10.0).floor();
            cells.push((k, n, [6.2e-6, 0.03, 0.5, 0.97][(i % 4) as usize]));
        }
        for rho in [1e-5, 1e-3, 0.02, 0.4, 0.99] {
            let t = (1.0 - rho) / rho;
            let want: Vec<u64> = (cells.iter())
                .map(|c| cell_ll(c, t, ln_gamma(t)).to_bits())
                .collect();
            let mut fast = Vec::new();
            bb_cell_lls(&cells, t, |v| fast.push(v.to_bits()));
            assert!(fast == want, "rho {rho}");
        }
    }

    #[test]
    fn shared_shape_sum_matches_the_scalar_loop_bits() {
        let cells: Vec<(f64, f64)> = (0..103_u32)
            .map(|i| (f64::from(i % 7), f64::from(6 + (i * 31) % 500)))
            .collect();
        for (mu, rho) in [(1e-5, 1e-5), (0.03, 0.1), (0.9, 0.7)] {
            let t = (1.0 - rho) / rho;
            let (a, b) = (mu * t, (1.0 - mu) * t);
            let base = ln_gamma(t) - ln_gamma(a) - ln_gamma(b);
            let want = cells.iter().fold(-0.25, |acc, &(k, n)| {
                acc + (base + ln_gamma(k + a) + ln_gamma(n - k + b) - ln_gamma(n + t))
            });
            let got = add_bb_lls(-0.25, &cells, (a, b), t);
            assert_eq!(got.to_bits(), want.to_bits(), "mu {mu} rho {rho}");
        }
    }
}
