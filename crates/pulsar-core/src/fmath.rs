//! CPU-independent transcendental functions (rule 4, determinism). `f64::exp`/`ln`/`sin`/... call
//! the system libm, and glibc's x86-64 build picks FMA or non-FMA code per CPU at runtime, so one
//! binary gives last-bit-different results on e.g. Ivy Bridge vs Broadwell. The pure-Rust `libm`
//! crate has no runtime dispatch. `clippy.toml` disallows the `f64` methods so call sites use these.

pub use libm::{atan, cos, exp, exp2, log as ln, log1p as ln_1p, log2, pow as powf, sin, tan};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::{
        exact_beta_binomial_two_sided_p as bb_p, exact_binomial_two_sided_p, ln_gamma,
        negative_binomial_two_sided_p, student_t_two_sided_p,
    };

    /// Hash of the result bits of `f` over `i in 0..n`; any one-ulp change anywhere changes it.
    fn bits_hash(n: u32, f: impl Fn(u32) -> f64) -> u64 {
        (0..n).fold(0xcbf2_9ce4_8422_2325, |h, i| {
            (h ^ f(i).to_bits()).wrapping_mul(0x100_0000_01b3)
        })
    }

    /// Bit-uniform positive grid 1e-12 ..= 1e6 and linear grid -32 ..< 32, built without libm.
    fn pos(i: u32) -> f64 {
        let (lo, hi) = (1e-12_f64.to_bits(), 1e6_f64.to_bits());
        f64::from_bits(lo + ((hi - lo) >> 12) * u64::from(i))
    }
    fn lin(i: u32) -> f64 {
        (f64::from(i) - 2048.0) / 64.0
    }

    /// Golden bit hashes, identical on every x86-64 CPU (Ivy Bridge .. Cascade Lake checked on the
    /// cluster); a change means the libm crate or a statistic's arithmetic changed, not the CPU.
    #[test]
    fn transcendental_and_tail_bits_are_pinned() {
        let got = [
            bits_hash(4096, |i| exp(lin(i))),
            bits_hash(4096, |i| exp2(lin(i))),
            bits_hash(4096, |i| ln(pos(i))),
            bits_hash(4096, |i| ln_1p(pos(i))),
            bits_hash(4096, |i| log2(pos(i))),
            bits_hash(4096, |i| powf(pos(i), -1.35)),
            bits_hash(4096, |i| sin(lin(i))),
            bits_hash(4096, |i| cos(lin(i))),
            bits_hash(4096, |i| tan(lin(i))),
            bits_hash(4096, |i| atan(lin(i))),
            bits_hash(4096, |i| ln_gamma(pos(i))),
            bits_hash(4096, |i| ln_gamma(lin(i) + 1e-3)),
            bits_hash(512, |i| exact_binomial_two_sided_p(i % 97, 97 + i % 400)),
            bits_hash(512, |i| {
                bb_p(
                    i % 53,
                    60 + i % 300,
                    0.02 + f64::from(i % 31) / 40.0,
                    1e-4 + f64::from(i % 17) / 60.0,
                )
            }),
            bits_hash(512, |i| {
                bb_p(i % 53, 60 + i % 300, 0.5, 1e-4 + f64::from(i % 17) / 60.0)
            }),
            bits_hash(512, |i| {
                student_t_two_sided_p(f64::from(i) / 40.0, 2.0 + f64::from(i % 50))
            }),
            bits_hash(512, |i| {
                negative_binomial_two_sided_p(
                    f64::from(i % 500),
                    1.0 + f64::from(i) / 7.0,
                    0.01 + f64::from(i % 13) / 20.0,
                )
            }),
        ];
        let golden: [u64; 17] = [
            0x4c10_4e2f_5c76_068c,
            0x8755_44b5_fbe8_6d25,
            0x587c_23b3_8356_b313,
            0xefe2_03c5_04c9_5ac1,
            0xb4ff_40c6_1326_9d0b,
            0x9ed2_3f35_778d_4c31,
            0x9a60_8703_8a12_70d3,
            0xade6_00ce_18ff_b6c8,
            0xb769_3016_9fb0_c539,
            0x62e7_3e0f_2f20_aa6d,
            0x4810_b189_23d6_4a49,
            0xbe97_9adb_36e2_56a6,
            0x9cf3_c026_98ee_f3ee,
            0x99db_bd7f_4782_3848,
            0x4dd6_9834_8d05_f080,
            0xa445_3bcf_7c7f_28de,
            0x9ba0_20b2_1b00_4236,
        ];
        assert_eq!(got, golden, "{got:#018x?}");
    }
}
