//! Configuration thresholds for streaming short-read VCF genotyping (`--out-vcf`).

use serde::{Deserialize, Serialize};

use crate::config::{CallPreset, PulsarConfig, ShortVcfParams};

/// Configuration thresholds for streaming short-read VCF genotyping (`--out-vcf`).
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ShortVcfConfig {
    pub min_depth: u32,
    pub min_alt_count: u32,
    pub min_af: f64,
    pub min_gq: u8,
    pub min_base_qual: u8,
    pub min_mapq: u8,
    pub sj_margin: u32,
    pub adar_filter: bool,
    pub clipped_end_filter: bool,
    pub hp_indel_filter: bool,
}

impl Default for ShortVcfConfig {
    fn default() -> Self {
        Self::from(ShortVcfParams::default())
    }
}

impl From<ShortVcfParams> for ShortVcfConfig {
    fn from(p: ShortVcfParams) -> Self {
        Self {
            min_depth: p.min_depth,
            min_alt_count: p.min_alt_count,
            min_af: p.min_af,
            min_gq: p.min_gq,
            min_base_qual: p.min_base_qual,
            min_mapq: p.min_mapq,
            sj_margin: p.sj_margin,
            adar_filter: p.adar_filter,
            clipped_end_filter: p.clipped_end_filter,
            hp_indel_filter: p.hp_indel_filter,
        }
    }
}

impl From<CallPreset> for ShortVcfConfig {
    fn from(preset: CallPreset) -> Self {
        let mut cfg = PulsarConfig::default();
        preset.apply_to_config(&mut cfg);
        Self::from(cfg.short_vcf)
    }
}
