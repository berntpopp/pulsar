//! Typed calling, phasing, fusion, and splice-screen config sections (`#99`).

use serde::{Deserialize, Serialize};
use std::fmt;

use crate::phasing::PhasingConfig;

use super::{PulsarConfig, PulsarPreset};

/// Configuration parse or `--set` override error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ConfigError {
    /// Missing `=` separator or malformed key syntax.
    InvalidSyntax(String),
    /// Unknown section or configuration key.
    UnknownKey(String),
    /// Invalid type, range, or enum value.
    InvalidValue(String),
}

impl fmt::Display for ConfigError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSyntax(msg) | Self::UnknownKey(msg) | Self::InvalidValue(msg) => {
                f.write_str(msg)
            }
        }
    }
}

impl std::error::Error for ConfigError {}

impl From<ConfigError> for String {
    fn from(err: ConfigError) -> Self {
        err.to_string()
    }
}

/// Long-read sequencing platform for platform-calibrated calling and phasing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum LongReadPlatform {
    /// `PacBio` `HiFi` / `Iso-Seq` / Kinnex.
    Hifi,
    /// Oxford Nanopore cDNA / direct-cDNA.
    OntCdna,
    /// Oxford Nanopore direct RNA.
    OntDrna,
}

impl LongReadPlatform {
    /// Resolve a long-read platform from a preset or platform string (`None` for short-read/unknown).
    #[must_use]
    pub fn from_preset_str(s: &str) -> Option<Self> {
        match s.trim() {
            "hifi" | "pacbio" | "isoseq" => Some(Self::Hifi),
            "ont-cdna" | "cdna" => Some(Self::OntCdna),
            "ont-drna" | "drna" => Some(Self::OntDrna),
            _ => None,
        }
    }

    /// Canonical kebab-case string representation.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Hifi => "hifi",
            Self::OntCdna => "ont-cdna",
            Self::OntDrna => "ont-drna",
        }
    }
}

/// Sensitivity/specificity calling profile (`--call-preset <balanced|sensitive|strict>`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum CallPreset {
    /// Exact default thresholds (100% bit-identical to pre-Wave-3 defaults).
    #[default]
    Balanced,
    /// Lowered depth/GQ/AF floors and relaxed phasing/singleton thresholds for higher recall.
    Sensitive,
    /// Raised depth/GQ/AF floors and tighter phasing linkage for higher precision.
    Strict,
}

impl CallPreset {
    /// Parse a calling preset identifier from CLI or TOML string.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim() {
            "balanced" => Some(Self::Balanced),
            "sensitive" => Some(Self::Sensitive),
            "strict" => Some(Self::Strict),
            _ => None,
        }
    }

    /// Canonical kebab-case string representation.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Balanced => "balanced",
            Self::Sensitive => "sensitive",
            Self::Strict => "strict",
        }
    }

    #[expect(
        clippy::trivially_copy_pass_by_ref,
        reason = "serde skip_serializing_if"
    )]
    pub(super) const fn is_balanced(&self) -> bool {
        matches!(self, Self::Balanced)
    }

    /// Apply this calling preset to `cfg`, resetting call-preset-managed thresholds from the
    /// active alignment preset first so switching presets never leaks stale values.
    pub fn apply_to_config(self, cfg: &mut PulsarConfig) {
        let base = PulsarPreset::parse(&cfg.preset)
            .map_or_else(PulsarConfig::default, PulsarConfig::from_preset);
        cfg.call_preset = self;
        cfg.short_vcf.min_depth = base.short_vcf.min_depth;
        cfg.short_vcf.min_alt_count = base.short_vcf.min_alt_count;
        cfg.short_vcf.min_af = base.short_vcf.min_af;
        cfg.short_vcf.min_gq = base.short_vcf.min_gq;
        cfg.phasing.min_depth = base.phasing.min_depth;
        cfg.phasing.min_alt_count = base.phasing.min_alt_count;
        cfg.phasing.min_af = base.phasing.min_af;
        cfg.phasing.max_af = base.phasing.max_af;
        cfg.phasing.min_gq = base.phasing.min_gq;
        cfg.phasing.min_hom_depth = base.phasing.min_hom_depth;
        cfg.phasing.min_indel_alt = base.phasing.min_indel_alt;
        cfg.phasing.min_indel_gq = base.phasing.min_indel_gq;
        cfg.phasing.min_edge_r2 = base.phasing.min_edge_r2;
        match self {
            Self::Balanced => {}
            Self::Sensitive => {
                cfg.short_vcf.min_depth = 4;
                cfg.short_vcf.min_alt_count = 2;
                cfg.short_vcf.min_gq = 12;
                cfg.phasing.min_depth = 4;
                cfg.phasing.min_alt_count = 2;
                cfg.phasing.min_af = 0.15;
                cfg.phasing.max_af = 0.85;
                cfg.phasing.min_gq = 12;
                cfg.phasing.min_hom_depth = 4;
                cfg.phasing.min_indel_alt = 2;
                cfg.phasing.min_indel_gq = 10;
                cfg.phasing.min_edge_r2 = 0.50;
            }
            Self::Strict => {
                cfg.short_vcf.min_depth = 12;
                cfg.short_vcf.min_alt_count = 4;
                cfg.short_vcf.min_af = 0.25;
                cfg.short_vcf.min_gq = 30;
                cfg.phasing.min_depth = 12;
                cfg.phasing.min_alt_count = 4;
                cfg.phasing.min_af = 0.25;
                cfg.phasing.min_gq = 30;
                cfg.phasing.min_hom_depth = 10;
                cfg.phasing.min_indel_alt = 4;
                cfg.phasing.min_indel_gq = 20;
                cfg.phasing.min_edge_r2 = 0.75;
            }
        }
    }
}

/// Bitwise `f64` equality for deterministic default-omission checks under `float_cmp = "deny"`.
pub(super) const fn f64_eq(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

pub(super) const fn default_on() -> bool {
    true
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
pub(super) const fn is_on(v: &bool) -> bool {
    *v
}

/// Serializable short-read inline `VCF` genotyping parameters (`[short_vcf]` section in TOML).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ShortVcfParams {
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

impl Default for ShortVcfParams {
    fn default() -> Self {
        Self {
            min_depth: 8,
            min_alt_count: 3,
            min_af: 0.0,
            min_gq: 20,
            min_base_qual: 20,
            min_mapq: 20,
            sj_margin: 5,
            adar_filter: true,
            clipped_end_filter: true,
            hp_indel_filter: true,
        }
    }
}

impl ShortVcfParams {
    /// Return `true` iff every field matches `Self::default()` bit-for-bit.
    #[must_use]
    pub fn is_default(&self) -> bool {
        self.eq_bits(&Self::default())
    }

    pub(super) const fn eq_bits(&self, other: &Self) -> bool {
        self.min_depth == other.min_depth
            && self.min_alt_count == other.min_alt_count
            && f64_eq(self.min_af, other.min_af)
            && self.min_gq == other.min_gq
            && self.min_base_qual == other.min_base_qual
            && self.min_mapq == other.min_mapq
            && self.sj_margin == other.sj_margin
            && self.adar_filter == other.adar_filter
            && self.clipped_end_filter == other.clipped_end_filter
            && self.hp_indel_filter == other.hp_indel_filter
    }
}

/// Serializable chimeric fusion detection parameters (`[fusion]` section in TOML).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FusionParams {
    pub min_reads: usize,
    pub max_stray_anchor: u32,
    pub merge_shadows: bool,
}

impl Default for FusionParams {
    fn default() -> Self {
        Self {
            min_reads: 2,
            max_stray_anchor: 10,
            merge_shadows: true,
        }
    }
}

impl FusionParams {
    /// Return `true` iff every field matches `Self::default()`.
    #[must_use]
    pub const fn is_default(&self) -> bool {
        self.min_reads == 2 && self.max_stray_anchor == 10 && self.merge_shadows
    }
}

/// Serializable cohort aberrant-splicing screen parameters (`[splice_screen]` section in TOML).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SpliceScreenParams {
    pub max_fdr: f64,
    pub min_delta_jaccard: f64,
    pub min_coverage: u32,
    pub paralog_ambig_frac: f64,
    pub min_samples: usize,
    pub top_k: usize,
}

impl Default for SpliceScreenParams {
    fn default() -> Self {
        Self {
            max_fdr: 0.05,
            min_delta_jaccard: 0.10,
            min_coverage: 10,
            paralog_ambig_frac: 0.50,
            min_samples: 25,
            top_k: 10,
        }
    }
}

impl SpliceScreenParams {
    /// Return `true` iff every field matches `Self::default()` bit-for-bit.
    #[must_use]
    pub fn is_default(&self) -> bool {
        self.eq_bits(&Self::default())
    }

    pub(super) const fn eq_bits(&self, other: &Self) -> bool {
        f64_eq(self.max_fdr, other.max_fdr)
            && f64_eq(self.min_delta_jaccard, other.min_delta_jaccard)
            && self.min_coverage == other.min_coverage
            && f64_eq(self.paralog_ambig_frac, other.paralog_ambig_frac)
            && self.min_samples == other.min_samples
            && self.top_k == other.top_k
    }
}

const fn def_min_gq() -> u8 {
    14
}
const fn def_min_hom_depth() -> u32 {
    8
}
const fn def_min_indel_alt() -> u32 {
    3
}
const fn def_min_indel_gq() -> u8 {
    14
}
const fn def_min_mapq() -> u8 {
    15
}
const fn def_max_hp_snv_run() -> u8 {
    4
}
const fn def_min_edge_r2() -> f64 {
    0.65
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_gq(v: &u8) -> bool {
    *v == def_min_gq()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_hom_depth(v: &u32) -> bool {
    *v == def_min_hom_depth()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_indel_alt(v: &u32) -> bool {
    *v == def_min_indel_alt()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_indel_gq(v: &u8) -> bool {
    *v == def_min_indel_gq()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_mapq(v: &u8) -> bool {
    *v == def_min_mapq()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_max_hp_snv_run(v: &u8) -> bool {
    *v == def_max_hp_snv_run()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_edge_r2(v: &f64) -> bool {
    f64_eq(*v, def_min_edge_r2())
}

/// Serializable phasing & variant calling parameters (`[phasing]` section in TOML, `#17`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PhasingParams {
    pub min_depth: u32,
    pub min_alt_count: u32,
    pub min_af: f64,
    pub max_af: f64,
    pub sj_margin: u32,
    #[serde(default = "def_min_gq", skip_serializing_if = "is_def_min_gq")]
    pub min_gq: u8,
    #[serde(
        default = "def_min_hom_depth",
        skip_serializing_if = "is_def_min_hom_depth"
    )]
    pub min_hom_depth: u32,
    #[serde(
        default = "def_min_indel_alt",
        skip_serializing_if = "is_def_min_indel_alt"
    )]
    pub min_indel_alt: u32,
    #[serde(
        default = "def_min_indel_gq",
        skip_serializing_if = "is_def_min_indel_gq"
    )]
    pub min_indel_gq: u8,
    #[serde(default = "def_min_mapq", skip_serializing_if = "is_def_min_mapq")]
    pub min_mapq: u8,
    #[serde(
        default = "def_max_hp_snv_run",
        skip_serializing_if = "is_def_max_hp_snv_run"
    )]
    pub max_hp_snv_run: u8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_flank_mismatches: Option<u8>,
    #[serde(
        default = "def_min_edge_r2",
        skip_serializing_if = "is_def_min_edge_r2"
    )]
    pub min_edge_r2: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub allow_homopolymer_indels: Option<bool>,
    #[serde(default = "default_on", skip_serializing_if = "is_on")]
    pub hap_consistency_filter: bool,
    #[serde(default = "default_on", skip_serializing_if = "is_on")]
    pub context_indel_error: bool,
    #[serde(default = "default_on", skip_serializing_if = "is_on")]
    pub cigar_pileup_fallback: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub platform: Option<LongReadPlatform>,
}

impl Default for PhasingParams {
    fn default() -> Self {
        let p = PhasingConfig::default();
        Self {
            min_depth: p.min_depth,
            min_alt_count: p.min_alt_count,
            min_af: p.min_af,
            max_af: p.max_af,
            sj_margin: p.sj_margin,
            min_gq: def_min_gq(),
            min_hom_depth: def_min_hom_depth(),
            min_indel_alt: def_min_indel_alt(),
            min_indel_gq: def_min_indel_gq(),
            min_mapq: def_min_mapq(),
            max_hp_snv_run: def_max_hp_snv_run(),
            max_flank_mismatches: None,
            min_edge_r2: def_min_edge_r2(),
            allow_homopolymer_indels: None,
            hap_consistency_filter: true,
            context_indel_error: true,
            cigar_pileup_fallback: true,
            platform: None,
        }
    }
}

impl PhasingParams {
    /// Convert to [`PhasingConfig`].
    #[must_use]
    pub const fn to_phasing_config(self) -> PhasingConfig {
        let platform = match self.platform {
            Some(p) => p,
            None => LongReadPlatform::OntCdna,
        };
        let allow_homopolymer_indels = match self.allow_homopolymer_indels {
            Some(v) => v,
            None => matches!(platform, LongReadPlatform::Hifi),
        };
        PhasingConfig {
            min_depth: self.min_depth,
            min_alt_count: self.min_alt_count,
            min_af: self.min_af,
            max_af: self.max_af,
            sj_margin: self.sj_margin,
            allow_homopolymer_indels,
            platform,
            min_gq: self.min_gq,
            min_hom_depth: self.min_hom_depth,
            min_indel_alt: self.min_indel_alt,
            min_indel_gq: self.min_indel_gq,
            min_mapq: self.min_mapq,
            max_hp_snv_run: self.max_hp_snv_run,
            max_flank_mismatches: self.max_flank_mismatches,
            min_edge_r2: self.min_edge_r2,
            hap_consistency_filter: self.hap_consistency_filter,
            context_indel_error: self.context_indel_error,
            cigar_pileup_fallback: self.cigar_pileup_fallback,
        }
    }

    /// Convert to [`PhasingConfig`], resolving `platform` from `self.platform` or `preset`.
    #[must_use]
    pub fn to_phasing_config_for_preset(self, preset: &str) -> PhasingConfig {
        let platform = self
            .platform
            .or_else(|| LongReadPlatform::from_preset_str(preset))
            .unwrap_or(LongReadPlatform::OntCdna);
        let allow_homopolymer_indels = self
            .allow_homopolymer_indels
            .unwrap_or(platform == LongReadPlatform::Hifi);
        PhasingConfig {
            allow_homopolymer_indels,
            platform,
            ..self.to_phasing_config()
        }
    }
}
