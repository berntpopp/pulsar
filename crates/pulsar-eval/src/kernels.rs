//! Kernels that only the hardware micro-benchmarks (`H1`..`H3`, [`crate::smoke`]) run; `pulsar align` uses none of them.

pub mod binning;
pub mod bucket_index;
mod myers_simd;
pub mod probe_simd;
pub mod realign_cascade;
pub mod sort_key;
mod tier0_simd;
