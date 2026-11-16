//! `pulsar-core`: Pure, synchronous, zero-I/O computational kernels for PULSAR.
//!
//! Implements 2-bit/Purine-Pyrimidine (RY) syncmers, two-stage CCD-local write-combining
//! radix binning, 64-byte cache-line hash/VCF graph structures, Zen 5 AVX-512 horizontal
//! abridged realignment, and inline zero-BAM `FRASER 2.0` / `Outrigger` splicing tensors.

pub mod aligner;
mod aligner_denovo;
mod aligner_exec;
mod aligner_extend;
pub use aligner_exec::PairedStreamState;
pub mod aligner_long;
mod aligner_long_cand;
mod aligner_long_chain;
pub mod aligner_long_cigar;
mod aligner_long_gapdp;
mod aligner_long_junc;
mod aligner_long_nw;
mod aligner_long_nw_simd;
pub mod aligner_long_seed;
mod aligner_long_split;
mod aligner_mate;
mod aligner_overhang_scan;
mod aligner_rescue;
mod aligner_site_pair;
mod aligner_verify;
pub mod binning;
pub mod causal_splice;
pub mod config;
pub mod coverage;
mod coverage_regions;
pub mod fmath;
pub mod fusion_flank;
pub mod index;
pub mod index_dense;
mod index_simd;
pub mod junction_learn;
pub mod outrider_ae;
pub mod outrider_null;
pub mod outrider_qsel;
pub mod phasing;
pub mod phasing_indel;
mod phasing_mec;
pub mod phasing_model;
mod phasing_sites;
mod pos_sums;
pub mod qc;
pub mod quant;
mod quant_ase_calls;
pub mod quant_diff;
pub mod quant_outrider;
mod quant_vcf_ase;
pub mod realign;
mod realign_myers;
mod realign_split;
mod realign_tier0;
mod realign_tiled;
pub mod ref_planes;
pub mod seq;
pub mod short_vcf;
mod short_vcf_kinship;
mod splice_motif;
pub mod splice_refine;
pub mod splicing;
mod splicing_cohort;
mod splicing_events;
pub mod splicing_gene;
pub mod stats;
pub use stats::*;
