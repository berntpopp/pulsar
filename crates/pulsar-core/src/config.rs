//! Layered configuration (`Default` → `--preset` → `--config <params.toml>` → CLI overrides),
//! canonical TOML serialization/parsing, and pure-Rust FIPS 180-4 SHA-256 hashing (`#17`, `#19`).

use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::PathBuf;

use crate::splicing::{DEFAULT_JACCARD_PSEUDOCOUNT, Fraser2OutlierConfig, SpliceTensorConfig};

mod call_params;
mod junction_switches;
mod library_strand;
mod linked_keys;
mod toml_apply;
use call_params::default_on;
pub use call_params::{
    CallPreset, ConfigError, FusionParams, LongReadPlatform, PhasingParams, ShortVcfParams,
    SpliceScreenParams,
};
pub use junction_switches::JunctionSwitches;
pub use library_strand::LibraryStrand;
use linked_keys::LinkedKeys;
use toml_apply::parse_bool_line as parse_bool;

const fn def_lr_snap_bp() -> u32 {
    8
}
const fn def_lr_min_internal_exon() -> u32 {
    10
}
const fn def_min_learn_fragments() -> u16 {
    3
}
const fn def_min_learn_anchor() -> u16 {
    12
}
const fn def_max_paralog_novel_nh() -> u8 {
    8
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_lr_snap_bp(v: &u32) -> bool {
    *v == def_lr_snap_bp()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_lr_min_internal_exon(v: &u32) -> bool {
    *v == def_lr_min_internal_exon()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_learn_fragments(v: &u16) -> bool {
    *v == def_min_learn_fragments()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_min_learn_anchor(v: &u16) -> bool {
    *v == def_min_learn_anchor()
}
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_def_max_paralog_novel_nh(v: &u8) -> bool {
    *v == def_max_paralog_novel_nh()
}

/// Runtime alignment parameters for [`crate::aligner::PairedStreamState`].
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
    /// `#370`: without `--vcf`, use the inline genotyper's `0/1` SNV calls as unphased gene-ASE
    /// sites, minus editing-pattern sites (ADAR A>G by gene strand; APOBEC1 C>T only in its `WCA`
    /// context). TOML `align.ase_from_calls`, CLI `--ase-from-calls`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ase_from_calls: bool,
    /// `#365` junction-recall switches (`align.junction_*`, env `PULSAR_JUNCTION_*`); `exact_annot` on.
    #[serde(flatten)]
    pub junction: JunctionSwitches,
    /// `--count-ambiguous drop` (`#368`, TOML `align.count_drop_ambiguous`): `--out-counts` leaves
    /// a fragment on exons of two or more genes unassigned. Off: the max-overlap gene gets it.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub count_drop_ambiguous: bool,
    /// `--count-multimappers unique` (`#368`, TOML `align.count_unique_only`): `--out-counts` skips
    /// short-read fragments with `NH > 1`. Off: a multi-mapper counts once at its primary locus.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub count_unique_only: bool,
    /// Long-read annotated-junction snap radius in bp (`align.lr_snap_bp`, default `8`).
    #[serde(default = "def_lr_snap_bp", skip_serializing_if = "is_def_lr_snap_bp")]
    pub lr_snap_bp: u32,
    /// Minimum aligned `M` bases for an internal long-read exon (`align.lr_min_internal_exon`, default `10`).
    #[serde(
        default = "def_lr_min_internal_exon",
        skip_serializing_if = "is_def_lr_min_internal_exon"
    )]
    pub lr_min_internal_exon: u32,
    /// Minimum fragments required to learn a two-pass novel junction (`align.min_learn_fragments`, default `3`).
    #[serde(
        default = "def_min_learn_fragments",
        skip_serializing_if = "is_def_min_learn_fragments"
    )]
    pub min_learn_fragments: u16,
    /// Minimum overhang anchor to learn a two-pass novel junction (`align.min_learn_anchor`, default `12`).
    #[serde(
        default = "def_min_learn_anchor",
        skip_serializing_if = "is_def_min_learn_anchor"
    )]
    pub min_learn_anchor: u16,
    /// Max `NH` multiplicity for learning paralog-skipping novel junctions (`align.max_paralog_novel_nh`, default `8`).
    #[serde(
        default = "def_max_paralog_novel_nh",
        skip_serializing_if = "is_def_max_paralog_novel_nh"
    )]
    pub max_paralog_novel_nh: u8,
}

impl AlignConfig {
    /// Edit budget of a read of `read_len` bases. `max_edits` is the budget of a read of up to 110 bp;
    /// it grows with the read length beyond that, at most to `read_len / 11` (the default 10 gives
    /// 13 at 150 bp), so a small value stays a cap and `0` admits exact alignments only.
    #[must_use]
    pub const fn max_edits_for_len(&self, read_len: u8) -> u8 {
        let base = if self.max_edits < 10 {
            self.max_edits
        } else {
            10
        };
        #[expect(clippy::cast_possible_truncation, reason = "<= 10 * 255 / 110 = 23")]
        let scaled = (base as u16 * read_len as u16).div_euclid(110) as u8;
        if scaled > self.max_edits {
            scaled
        } else {
            self.max_edits
        }
    }

    /// Substitutions the ungapped fast path accepts: `max_subs_tier0`, within the edit budget.
    #[must_use]
    pub(crate) const fn fast_subs_for_len(&self, read_len: u8) -> u8 {
        let cap = self.max_edits_for_len(read_len);
        if self.max_subs_tier0 < cap {
            self.max_subs_tier0
        } else {
            cap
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
            count_drop_ambiguous: false,
            count_unique_only: false,
            lr_snap_bp: def_lr_snap_bp(),
            lr_min_internal_exon: def_lr_min_internal_exon(),
            min_learn_fragments: def_min_learn_fragments(),
            min_learn_anchor: def_min_learn_anchor(),
            max_paralog_novel_nh: def_max_paralog_novel_nh(),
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

/// Complete resolved configuration for a pulsar run (`#17`).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PulsarConfig {
    /// Active preset name (`sr`, `ont-drna`, `ont-cdna`, `hifi`).
    pub preset: String,
    /// Calling sensitivity/specificity preset (`balanced` default, omitted when balanced).
    #[serde(default, skip_serializing_if = "CallPreset::is_balanced")]
    pub call_preset: CallPreset,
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
    /// Short-read inline `VCF` genotyping parameters (`[short_vcf]`).
    #[serde(default, skip_serializing_if = "ShortVcfParams::is_default")]
    pub short_vcf: ShortVcfParams,
    /// Chimeric fusion detection parameters (`[fusion]`).
    #[serde(default, skip_serializing_if = "FusionParams::is_default")]
    pub fusion: FusionParams,
    /// Cohort aberrant-splicing screen parameters (`[splice_screen]`).
    #[serde(default, skip_serializing_if = "SpliceScreenParams::is_default")]
    pub splice_screen: SpliceScreenParams,
    /// Explicit scratch directory for unlinked sort and long-read spill files (`--tmp-dir`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tmp_dir: Option<PathBuf>,
    /// Emit zero-count genes in `--out-counts` (`--include-zero-genes`, opt-in).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub include_zero_genes: bool,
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
                // `aligner_long` controls full-length long-read chaining; `max_edits` applies to
                // short/tiled verification (see `AlignConfig::max_edits_for_len`).
                align.max_edits = 8;
                phasing.min_af = 0.20;
                phasing.max_af = 0.80;
                phasing.min_hom_depth = 5;
            }
        }
        Self {
            preset: preset.as_str().to_owned(),
            call_preset: CallPreset::Balanced,
            seed: 42,
            threads: 1,
            align,
            splice_tensor: SpliceTensorConfig::default(),
            phasing,
            outlier: OutlierParams::default(),
            short_vcf: ShortVcfParams::default(),
            fusion: FusionParams::default(),
            splice_screen: SpliceScreenParams::default(),
            tmp_dir: None,
            include_zero_genes: false,
        }
    }

    /// Compute the hex-encoded SHA-256 digest of the canonical TOML representation.
    #[must_use]
    pub fn sha256_hex(&self) -> String {
        sha256_hex(self.to_toml_string().as_bytes())
    }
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
mod tests;
