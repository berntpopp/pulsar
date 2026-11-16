//! Layered configuration (`Default` → `--preset` → `--config <params.toml>` → CLI overrides),
//! canonical TOML serialization/parsing, and pure-Rust FIPS 180-4 SHA-256 hashing (`#17`, `#19`).

use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

use crate::phasing::PhasingConfig;
use crate::splicing::{DEFAULT_JACCARD_PSEUDOCOUNT, Fraser2OutlierConfig, SpliceTensorConfig};

mod junction_switches;
mod library_strand;
pub use junction_switches::JunctionSwitches;
pub use library_strand::LibraryStrand;

/// Runtime alignment parameters for [`crate::aligner::align_paired_batch`].
#[derive(Debug, Copy, Clone, Serialize, Deserialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent switches, one TOML key each"
)]
pub struct AlignConfig {
    pub max_subs_tier0: u8,
    pub max_edits: u8,
    pub max_intron_len: u32,
    pub min_splice_anchor: u16,
    pub jaccard_pseudocount: f64,
    /// v0.21 option A (on by default, `results/v0.21_overhang_approx.md`): a mate-facing overhang
    /// may only splice up to the placed mate's outer end (+1 kb). TOML `align.overhang_mate_bound`,
    /// env `PULSAR_OVERHANG_MATE_BOUND=0|1`; off = v0.20 scans.
    #[serde(default = "default_on")]
    pub overhang_mate_bound: bool,
    /// v0.21 option D (on by default): one near-overhang k-mer scan per call, each breakpoint
    /// verified at its hits. TOML `align.overhang_single_scan`, env `PULSAR_OVERHANG_SINGLE_SCAN=0|1`.
    #[serde(default = "default_on")]
    pub overhang_single_scan: bool,
    /// Library strandedness for `--out-counts` (`#368`): TOML `align.library_strand`, CLI
    /// `--library-strand`. `none` (default) leaves every output unchanged and is not written out.
    #[serde(default, skip_serializing_if = "LibraryStrand::is_unstranded")]
    pub library_strand: LibraryStrand,
    /// `#370`: credit a gene-ASE het site to every gene with an exon over it, not one best gene.
    /// TOML `align.ase_overlap_all`, CLI `--ase-overlap all`; off by default and then not written.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ase_overlap_all: bool,
    /// `#370`: without `--vcf`, use the inline genotyper's `0/1` SNV calls (editing-pattern sites
    /// dropped) as unphased gene-ASE sites. TOML `align.ase_from_calls`, CLI `--ase-from-calls`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ase_from_calls: bool,
    /// `#365` junction-recall switches (`align.junction_*`, env `PULSAR_JUNCTION_*`), off by default.
    #[serde(flatten)]
    pub junction: JunctionSwitches,
}

const fn default_on() -> bool {
    true
}

impl AlignConfig {
    /// Length-scaled edit budget (`10` for `<= 119` bp reads; `~9%` for `121..192` bp reads).
    #[must_use]
    pub const fn max_edits_for_len(&self, read_len: u8) -> u8 {
        let s = read_len.div_euclid(11);
        if s > self.max_edits {
            s
        } else {
            self.max_edits
        }
    }
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            max_subs_tier0: 2,
            max_edits: 10,
            max_intron_len: 500_000,
            min_splice_anchor: 5,
            jaccard_pseudocount: DEFAULT_JACCARD_PSEUDOCOUNT,
            overhang_mate_bound: true,
            overhang_single_scan: true,
            library_strand: LibraryStrand::Unstranded,
            ase_overlap_all: false,
            ase_from_calls: false,
            junction: JunctionSwitches::default(),
        }
    }
}

/// Named alignment and calling presets (`--preset <sr|ont-drna|ont-cdna|hifi>`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum PulsarPreset {
    /// Illumina paired-end short-read RNA-seq (`sr`).
    Sr,
    /// Oxford Nanopore direct RNA sequencing (`ont-drna`).
    OntDrna,
    /// Oxford Nanopore cDNA / direct-cDNA sequencing (`ont-cdna`).
    OntCdna,
    /// `PacBio` `HiFi` / `Iso-Seq` / Kinnex full-length RNA sequencing (`hifi`).
    Hifi,
}

impl PulsarPreset {
    /// Parse a preset identifier from CLI or TOML string.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim() {
            "sr" | "short-read" | "illumina" | "grch38_strict" | "grch38-strict" => Some(Self::Sr),
            "ont-drna" | "drna" => Some(Self::OntDrna),
            "ont-cdna" | "cdna" => Some(Self::OntCdna),
            "hifi" | "pacbio" | "isoseq" => Some(Self::Hifi),
            _ => None,
        }
    }

    /// Canonical kebab-case string representation.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Sr => "sr",
            Self::OntDrna => "ont-drna",
            Self::OntCdna => "ont-cdna",
            Self::Hifi => "hifi",
        }
    }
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
        }
    }
}

impl PhasingParams {
    /// Convert to [`PhasingConfig`].
    #[must_use]
    pub const fn to_phasing_config(self) -> PhasingConfig {
        PhasingConfig {
            min_depth: self.min_depth,
            min_alt_count: self.min_alt_count,
            min_af: self.min_af,
            max_af: self.max_af,
            sj_margin: self.sj_margin,
        }
    }
}

/// Serializable cohort intron-Jaccard beta-binomial outlier parameters (`[outlier]` section in TOML).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutlierParams {
    pub pseudocount: f64,
    pub min_coverage: u32,
    pub min_delta_jaccard: f64,
    pub fdr_alpha: f64,
    pub rho_dispersion: f64,
}

impl Default for OutlierParams {
    fn default() -> Self {
        Self {
            pseudocount: 0.1,
            min_coverage: 10,
            min_delta_jaccard: 0.1,
            fdr_alpha: 0.05,
            rho_dispersion: 0.01,
        }
    }
}

impl OutlierParams {
    /// Convert to [`Fraser2OutlierConfig`].
    #[must_use]
    pub const fn to_fraser2_config(self) -> Fraser2OutlierConfig {
        Fraser2OutlierConfig {
            pseudocount: self.pseudocount,
            rho_dispersion: self.rho_dispersion,
            min_coverage: self.min_coverage,
            min_delta_jaccard: self.min_delta_jaccard,
            max_fdr: self.fdr_alpha,
        }
    }
}

/// Complete resolved configuration for a PULSAR run (`#17`).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PulsarConfig {
    /// Active preset name (`sr`, `ont-drna`, `ont-cdna`, `hifi`).
    pub preset: String,
    /// Master deterministic PRNG seed (`ChaCha8Rng` / `ChaCha20Rng`).
    pub seed: u64,
    /// Number of worker threads (`1` default; overridden by `-t`/`--threads`).
    pub threads: usize,
    /// Alignment parameters.
    pub align: AlignConfig,
    /// Splice tensor parameters.
    pub splice_tensor: SpliceTensorConfig,
    /// Diploid variant calling, MEC phasing, and ASE/ASJ parameters.
    pub phasing: PhasingParams,
    /// Cohort intron-Jaccard beta-binomial outlier parameters.
    pub outlier: OutlierParams,
}

impl Default for PulsarConfig {
    fn default() -> Self {
        Self::from_preset(PulsarPreset::Sr)
    }
}

impl PulsarConfig {
    /// Construct a configuration initialized from a named preset (`#17`).
    ///
    /// Note: Variant/phasing `min_depth` is fixed across sample scales (never lowered
    /// for multi-sample runs, preventing scale-dependent precision drift).
    #[must_use]
    pub fn from_preset(preset: PulsarPreset) -> Self {
        let mut align = AlignConfig::default();
        let mut phasing = PhasingParams::default();
        match preset {
            PulsarPreset::Sr => {}
            PulsarPreset::OntDrna => {
                align.max_edits = 24;
            }
            PulsarPreset::OntCdna => {
                align.max_edits = 20;
            }
            PulsarPreset::Hifi => {
                // `aligner_long` controls full-length long-read chaining; `max_edits` applies to short/tiled verification.
                align.max_edits = 8;
                phasing.min_af = 0.20;
                phasing.max_af = 0.80;
            }
        }
        Self {
            preset: preset.as_str().to_owned(),
            seed: 42,
            threads: 1,
            align,
            splice_tensor: SpliceTensorConfig::default(),
            phasing,
            outlier: OutlierParams::default(),
        }
    }

    /// Serialize the resolved configuration into deterministic canonical TOML (`<out>.config.toml`).
    #[must_use]
    pub fn to_toml_string(&self) -> String {
        let mut out = String::with_capacity(1024);
        let _ = writeln!(out, "# PULSAR resolved configuration (Issue #17)");
        let _ = writeln!(out, "preset = {:?}", self.preset);
        let _ = writeln!(out, "seed = {}", self.seed);
        let _ = writeln!(out, "threads = {}\n", self.threads);

        let _ = writeln!(out, "[align]");
        let _ = writeln!(out, "max_subs_tier0 = {}", self.align.max_subs_tier0);
        let _ = writeln!(out, "max_edits = {}", self.align.max_edits);
        let _ = writeln!(out, "max_intron_len = {}", self.align.max_intron_len);
        let _ = writeln!(out, "min_splice_anchor = {}", self.align.min_splice_anchor);
        let _ = writeln!(
            out,
            "jaccard_pseudocount = {:.6}",
            self.align.jaccard_pseudocount
        );
        let _ = writeln!(
            out,
            "overhang_mate_bound = {}",
            self.align.overhang_mate_bound
        );
        let _ = writeln!(
            out,
            "overhang_single_scan = {}",
            self.align.overhang_single_scan
        );
        if !self.align.library_strand.is_unstranded() {
            let strand = self.align.library_strand.as_str();
            let _ = writeln!(out, "library_strand = {strand:?}");
        }
        let ase = [
            ("ase_overlap_all", self.align.ase_overlap_all),
            ("ase_from_calls", self.align.ase_from_calls),
        ];
        for (key, _) in ase.iter().filter(|(_, on)| *on) {
            let _ = writeln!(out, "{key} = true");
        }
        self.align.junction.write_toml(&mut out);
        let _ = writeln!(out);

        let _ = writeln!(out, "[splice_tensor]");
        let _ = writeln!(out, "min_anchor = {}\n", self.splice_tensor.min_anchor);

        let _ = writeln!(out, "[phasing]");
        let _ = writeln!(out, "min_depth = {}", self.phasing.min_depth);
        let _ = writeln!(out, "min_alt_count = {}", self.phasing.min_alt_count);
        let _ = writeln!(out, "min_af = {:.6}", self.phasing.min_af);
        let _ = writeln!(out, "max_af = {:.6}", self.phasing.max_af);
        let _ = writeln!(out, "sj_margin = {}\n", self.phasing.sj_margin);

        let _ = writeln!(out, "[outlier]");
        let _ = writeln!(out, "pseudocount = {:.6}", self.outlier.pseudocount);
        let _ = writeln!(out, "min_coverage = {}", self.outlier.min_coverage);
        let _ = writeln!(
            out,
            "min_delta_jaccard = {:.6}",
            self.outlier.min_delta_jaccard
        );
        let _ = writeln!(out, "fdr_alpha = {:.6}", self.outlier.fdr_alpha);
        let _ = writeln!(out, "rho_dispersion = {:.6}", self.outlier.rho_dispersion);
        out
    }

    /// Compute the hex-encoded SHA-256 digest of the canonical TOML representation.
    #[must_use]
    pub fn sha256_hex(&self) -> String {
        sha256_hex(self.to_toml_string().as_bytes())
    }

    /// Apply key-value overrides from a TOML configuration string, rejecting unknown keys (`#17`).
    pub fn apply_toml_str(&mut self, toml_text: &str) -> Result<(), String> {
        // First pass: apply top-level `preset` first so earlier keys in TOML are not overwritten (#47).
        let mut section = "";
        for (line_idx, raw_line) in toml_text.lines().enumerate() {
            let line = raw_line.split('#').next().unwrap_or("").trim();
            if line.starts_with('[') && line.ends_with(']') {
                section = line[1..line.len() - 1].trim();
            } else if section.is_empty()
                && let Some((k, v)) = line.split_once('=')
                && k.trim() == "preset"
            {
                let s = unquote_toml_str(v);
                let p = PulsarPreset::parse(s)
                    .ok_or_else(|| format!("line {}: unknown preset '{s}'", line_idx + 1))?;
                *self = Self::from_preset(p);
            }
        }
        section = "";
        for (line_idx, raw_line) in toml_text.lines().enumerate() {
            let line = raw_line.split('#').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('[') && line.ends_with(']') {
                section = line[1..line.len() - 1].trim();
                if !matches!(section, "align" | "splice_tensor" | "phasing" | "outlier") {
                    return Err(format!(
                        "line {}: unknown TOML section [{section}]",
                        line_idx + 1
                    ));
                }
                continue;
            }
            let Some((k, v)) = line.split_once('=') else {
                return Err(format!("line {}: expected key = value", line_idx + 1));
            };
            self.apply_toml_kv(section, k.trim(), unquote_toml_str(v), line_idx + 1)?;
        }
        Ok(())
    }

    fn apply_toml_kv(
        &mut self,
        section: &str,
        key: &str,
        val: &str,
        line: usize,
    ) -> Result<(), String> {
        match (section, key) {
            ("", "preset") => {
                let p = PulsarPreset::parse(val)
                    .ok_or_else(|| format!("line {line}: unknown preset '{val}'"))?;
                p.as_str().clone_into(&mut self.preset);
            }
            ("", "seed") => self.seed = parse_u64(val, line)?,
            ("", "threads") => self.threads = parse_usize(val, line)?,
            ("align", _) => self.apply_align_kv(key, val, line)?,
            ("splice_tensor", "min_anchor") => {
                self.splice_tensor.min_anchor = parse_u16(val, line)?;
            }
            ("phasing", _) => self.apply_phasing_kv(key, val, line)?,
            ("outlier", _) => self.apply_outlier_kv(key, val, line)?,
            _ => {
                return Err(format!(
                    "line {line}: unknown configuration key '{section}.{key}'"
                ));
            }
        }
        Ok(())
    }

    fn apply_align_kv(&mut self, key: &str, val: &str, line: usize) -> Result<(), String> {
        match key {
            "max_subs_tier0" => self.align.max_subs_tier0 = parse_u8(val, line)?,
            "max_edits" => self.align.max_edits = parse_u8(val, line)?,
            "max_intron_len" => self.align.max_intron_len = parse_u32(val, line)?,
            "min_splice_anchor" => self.align.min_splice_anchor = parse_u16(val, line)?,
            "jaccard_pseudocount" => self.align.jaccard_pseudocount = parse_f64(val, line)?,
            "overhang_mate_bound" => self.align.overhang_mate_bound = parse_bool(val, line)?,
            "overhang_single_scan" => self.align.overhang_single_scan = parse_bool(val, line)?,
            "ase_overlap_all" => self.align.ase_overlap_all = parse_bool(val, line)?,
            "ase_from_calls" => self.align.ase_from_calls = parse_bool(val, line)?,
            "library_strand" => {
                self.align.library_strand = LibraryStrand::parse(val).ok_or_else(|| {
                    format!("line {line}: library_strand must be none|forward|reverse")
                })?;
            }
            _ if self.align.junction.apply_kv(key, val, line)? => {}
            _ => return Err(format!("line {line}: unknown key 'align.{key}'")),
        }
        Ok(())
    }

    fn apply_phasing_kv(&mut self, key: &str, val: &str, line: usize) -> Result<(), String> {
        match key {
            "min_depth" => self.phasing.min_depth = parse_u32(val, line)?,
            "min_alt_count" => self.phasing.min_alt_count = parse_u32(val, line)?,
            "min_af" => self.phasing.min_af = parse_f64(val, line)?,
            "max_af" => self.phasing.max_af = parse_f64(val, line)?,
            "sj_margin" => self.phasing.sj_margin = parse_u32(val, line)?,
            _ => return Err(format!("line {line}: unknown key 'phasing.{key}'")),
        }
        Ok(())
    }

    fn apply_outlier_kv(&mut self, key: &str, val: &str, line: usize) -> Result<(), String> {
        match key {
            "pseudocount" => self.outlier.pseudocount = parse_f64(val, line)?,
            "min_coverage" => self.outlier.min_coverage = parse_u32(val, line)?,
            "min_delta_jaccard" => self.outlier.min_delta_jaccard = parse_f64(val, line)?,
            "fdr_alpha" => self.outlier.fdr_alpha = parse_f64(val, line)?,
            "rho_dispersion" => self.outlier.rho_dispersion = parse_f64(val, line)?,
            _ => return Err(format!("line {line}: unknown key 'outlier.{key}'")),
        }
        Ok(())
    }
}

fn unquote_toml_str(v: &str) -> &str {
    v.trim().trim_matches(|c| c == '"' || c == '\'')
}

fn parse_u8(v: &str, line: usize) -> Result<u8, String> {
    v.parse::<u8>()
        .map_err(|e| format!("line {line}: invalid u8 '{v}': {e}"))
}
fn parse_u16(v: &str, line: usize) -> Result<u16, String> {
    v.parse::<u16>()
        .map_err(|e| format!("line {line}: invalid u16 '{v}': {e}"))
}
fn parse_u32(v: &str, line: usize) -> Result<u32, String> {
    v.parse::<u32>()
        .map_err(|e| format!("line {line}: invalid u32 '{v}': {e}"))
}
fn parse_u64(v: &str, line: usize) -> Result<u64, String> {
    v.parse::<u64>()
        .map_err(|e| format!("line {line}: invalid u64 '{v}': {e}"))
}
fn parse_usize(v: &str, line: usize) -> Result<usize, String> {
    v.parse::<usize>()
        .map_err(|e| format!("line {line}: invalid usize '{v}': {e}"))
}
fn parse_bool(v: &str, line: usize) -> Result<bool, String> {
    v.parse::<bool>()
        .map_err(|e| format!("line {line}: invalid bool '{v}': {e}"))
}
fn parse_f64(v: &str, line: usize) -> Result<f64, String> {
    v.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite() && *x >= 0.0)
        .ok_or_else(|| format!("line {line}: invalid non-negative finite f64 '{v}'"))
}

#[rustfmt::skip]
const SHA256_K: [u32; 64] = [
    0x428a_2f98, 0x7137_4491, 0xb5c0_fbcf, 0xe9b5_dba5, 0x3956_c25b, 0x59f1_11f1, 0x923f_82a4, 0xab1c_5ed5,
    0xd807_aa98, 0x1283_5b01, 0x2431_85be, 0x550c_7dc3, 0x72be_5d74, 0x80de_b1fe, 0x9bdc_06a7, 0xc19b_f174,
    0xe49b_69c1, 0xefbe_4786, 0x0fc1_9dc6, 0x240c_a1cc, 0x2de9_2c6f, 0x4a74_84aa, 0x5cb0_a9dc, 0x76f9_88da,
    0x983e_5152, 0xa831_c66d, 0xb003_27c8, 0xbf59_7fc7, 0xc6e0_0bf3, 0xd5a7_9147, 0x06ca_6351, 0x1429_2967,
    0x27b7_0a85, 0x2e1b_2138, 0x4d2c_6dfc, 0x5338_0d13, 0x650a_7354, 0x766a_0abb, 0x81c2_c92e, 0x9272_2c85,
    0xa2bf_e8a1, 0xa81a_664b, 0xc24b_8b70, 0xc76c_51a3, 0xd192_e819, 0xd699_0624, 0xf40e_3585, 0x106a_a070,
    0x19a4_c116, 0x1e37_6c08, 0x2748_774c, 0x34b0_bcb5, 0x391c_0cb3, 0x4ed8_aa4a, 0x5b9c_ca4f, 0x682e_6ff3,
    0x748f_82ee, 0x78a5_636f, 0x84c8_7814, 0x8cc7_0208, 0x90be_fffa, 0xa450_6ceb, 0xbef9_a3f7, 0xc671_78f2,
];

/// Compress a single 64-byte FIPS 180-4 SHA-256 message block into `state`.
pub fn sha256_compress(state: &mut [u32; 8], block: &[u8; 64]) {
    let mut w = [0u32; 64];
    for (slot, chunk) in w.iter_mut().take(16).zip(block.as_chunks::<4>().0) {
        *slot = u32::from_be_bytes(*chunk);
    }
    for i in 16..64 {
        let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
        let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16]
            .wrapping_add(s0)
            .wrapping_add(w[i - 7])
            .wrapping_add(s1);
    }
    let mut r = *state;
    for i in 0..64 {
        let s1 = r[4].rotate_right(6) ^ r[4].rotate_right(11) ^ r[4].rotate_right(25);
        let ch = (r[4] & r[5]) ^ ((!r[4]) & r[6]);
        let temp1 = r[7]
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(SHA256_K[i])
            .wrapping_add(w[i]);
        let s0 = r[0].rotate_right(2) ^ r[0].rotate_right(13) ^ r[0].rotate_right(22);
        let maj = (r[0] & r[1]) ^ (r[0] & r[2]) ^ (r[1] & r[2]);
        let temp2 = s0.wrapping_add(maj);
        r = [
            temp1.wrapping_add(temp2),
            r[0],
            r[1],
            r[2],
            r[3].wrapping_add(temp1),
            r[4],
            r[5],
            r[6],
        ];
    }
    for (s, v) in state.iter_mut().zip(r) {
        *s = s.wrapping_add(v);
    }
}

/// Streaming SHA-256 over [`sha256_compress`]: `update` with any split of the input, then `finish`.
#[derive(Debug, Clone)]
pub struct Sha256 {
    state: [u32; 8],
    tail: [u8; 64],
    tail_len: usize,
    total: u64,
}

impl Default for Sha256 {
    fn default() -> Self {
        let state = [
            0x6a09_e667,
            0xbb67_ae85,
            0x3c6e_f372,
            0xa54f_f53a,
            0x510e_527f,
            0x9b05_688c,
            0x1f83_d9ab,
            0x5be0_cd19,
        ];
        Self {
            state,
            tail: [0; 64],
            tail_len: 0,
            total: 0,
        }
    }
}

impl Sha256 {
    /// Hash `data` after everything given so far.
    pub fn update(&mut self, mut data: &[u8]) {
        self.total += data.len() as u64;
        if self.tail_len > 0 {
            let take = (64 - self.tail_len).min(data.len());
            self.tail[self.tail_len..self.tail_len + take].copy_from_slice(&data[..take]);
            (self.tail_len, data) = (self.tail_len + take, &data[take..]);
            if self.tail_len < 64 {
                return;
            }
            let tail = self.tail;
            sha256_compress(&mut self.state, &tail);
        }
        let (blocks, rem) = data.as_chunks::<64>();
        for blk in blocks {
            sha256_compress(&mut self.state, blk);
        }
        self.tail[..rem.len()].copy_from_slice(rem);
        self.tail_len = rem.len();
    }

    /// Lowercase hex digest and the number of bytes hashed.
    #[must_use]
    pub fn finish(mut self) -> (String, u64) {
        let mut pad = [0u8; 128];
        pad[..self.tail_len].copy_from_slice(&self.tail[..self.tail_len]);
        pad[self.tail_len] = 0x80;
        let pad_total = if self.tail_len < 56 { 64 } else { 128 };
        pad[pad_total - 8..pad_total].copy_from_slice(&self.total.wrapping_mul(8).to_be_bytes());
        for blk in pad[..pad_total].as_chunks::<64>().0 {
            sha256_compress(&mut self.state, blk);
        }
        let hex = self
            .state
            .iter()
            .fold(String::with_capacity(64), |mut s, w| {
                let _ = write!(s, "{w:08x}");
                s
            });
        (hex, self.total)
    }
}

/// Compute the FIPS 180-4 SHA-256 digest of a byte slice and return lowercase hex.
#[must_use]
pub fn sha256_hex(data: &[u8]) -> String {
    let mut sha = Sha256::default();
    sha.update(data);
    sha.finish().0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sha256_nist_vectors() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    #[test]
    fn test_config_roundtrip_and_unknown_field_rejection() {
        let cfg = PulsarConfig::from_preset(PulsarPreset::OntDrna);
        assert_eq!(cfg.align.max_edits, 24);
        let toml_text = cfg.to_toml_string();
        let mut parsed = PulsarConfig::default();
        assert!(parsed.apply_toml_str(&toml_text).is_ok());
        assert_eq!(cfg.to_toml_string(), parsed.to_toml_string());
        assert!(
            parsed
                .apply_toml_str("[phasing]\nunknown_knob = 123\n")
                .is_err()
        );

        let mut reordered = PulsarConfig::default();
        assert!(
            reordered
                .apply_toml_str("seed = 99\nthreads = 4\npreset = 'grch38_strict'\n")
                .is_ok()
        );
        assert_eq!(reordered.seed, 99);
        assert_eq!(reordered.threads, 4);
        assert_eq!(
            PulsarConfig::from_preset(PulsarPreset::Hifi)
                .align
                .max_edits,
            8
        );
        for bad in ["NaN", "inf", "-inf", "-1.0"] {
            assert!(
                parsed
                    .apply_toml_str(&format!("[outlier]\nfdr_alpha = {bad}\n"))
                    .is_err(),
                "expected {bad} to be rejected by parse_f64"
            );
        }
        assert!(
            parsed
                .apply_toml_str("[ align ]\nmax_intron_len = 123456\n")
                .is_ok()
        );
        assert_eq!(parsed.align.max_intron_len, 123_456);
    }

    /// The v0.21 overhang switches are on by default, written to the canonical TOML, and turn off
    /// (v0.20 scans) from it.
    #[test]
    fn overhang_switches_default_on_and_round_trip_off() {
        let on = PulsarConfig::default();
        assert!(on.align.overhang_mate_bound && on.align.overhang_single_scan);
        let mut off = PulsarConfig::default();
        let toml = "[align]\noverhang_mate_bound = false\noverhang_single_scan = false\n";
        assert!(off.apply_toml_str(toml).is_ok());
        assert!(!off.align.overhang_mate_bound && !off.align.overhang_single_scan);
        let mut back = PulsarConfig::default();
        assert!(back.apply_toml_str(&off.to_toml_string()).is_ok());
        assert!(!back.align.overhang_mate_bound && !back.align.overhang_single_scan);
        assert!(
            back.apply_toml_str("[align]\noverhang_mate_bound = 1\n")
                .is_err()
        );
    }
}
