//! Canonical TOML serialization, TOML parsing, and `--set` override dispatch for [`PulsarConfig`].

use std::fmt::Write as _;

use super::call_params::{
    CallPreset, ConfigError, FusionParams, LongReadPlatform, PhasingParams, ShortVcfParams,
    SpliceScreenParams, f64_eq,
};
use super::{
    AlignConfig, LibraryStrand, LinkedKeys, PulsarConfig, PulsarPreset, junction_switches,
};

impl PulsarConfig {
    /// Serialize the resolved configuration into deterministic canonical TOML (`<out>.config.toml`).
    ///
    /// New Wave 3 sections/keys are omitted when equal to both `Default` and the active
    /// `call_preset` baseline, keeping default-run outputs 100% byte-identical.
    #[must_use]
    pub fn to_toml_string(&self) -> String {
        let mut base =
            PulsarPreset::parse(&self.preset).map_or_else(Self::default, Self::from_preset);
        self.call_preset.apply_to_config(&mut base);
        let mut out = String::with_capacity(1024);
        let _ = writeln!(out, "# PULSAR resolved configuration (Issue #17)");
        let _ = writeln!(out, "preset = {:?}", self.preset);
        if !self.call_preset.is_balanced() {
            let _ = writeln!(out, "call_preset = {:?}", self.call_preset.as_str());
        }
        let _ = writeln!(out, "seed = {}", self.seed);
        let _ = writeln!(out, "threads = {}\n", self.threads);

        write_align_toml(&mut out, &self.align);
        let _ = writeln!(out, "[splice_tensor]");
        let _ = writeln!(out, "min_anchor = {}\n", self.splice_tensor.min_anchor);
        write_phasing_toml(&mut out, &self.phasing, &base.phasing);
        write_outlier_toml(&mut out, self);
        write_short_vcf_toml(&mut out, &self.short_vcf, &base.short_vcf);
        write_fusion_toml(&mut out, &self.fusion, &base.fusion);
        write_splice_screen_toml(&mut out, &self.splice_screen, &base.splice_screen);
        out
    }

    /// Apply key-value overrides from a TOML configuration string, rejecting unknown keys (`#17`).
    pub fn apply_toml_str(&mut self, toml_text: &str) -> Result<(), String> {
        self.apply_toml_presets(toml_text)?;
        let mut section = "";
        let mut linked = LinkedKeys::default();
        for (line_idx, raw_line) in toml_text.lines().enumerate() {
            let line = raw_line.split('#').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('[') && line.ends_with(']') {
                section = line[1..line.len() - 1].trim();
                if !is_known_section(section) {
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
            let key = k.trim();
            self.apply_kv(section, key, unquote_toml_str(v), false)
                .map_err(|e| format!("line {}: {e}", line_idx + 1))?;
            linked.note(section, key);
        }
        linked.resolve(self)
    }

    /// Apply a single `--set [section.]key=val` override with strict unknown-key and value checks.
    pub fn apply_set_override(&mut self, kv: &str) -> Result<(), ConfigError> {
        let Some((lhs, raw_val)) = kv.split_once('=') else {
            return Err(ConfigError::InvalidSyntax(format!(
                "expected '[section.]key=val', got '{kv}'"
            )));
        };
        let lhs = lhs.trim();
        if lhs.is_empty() {
            return Err(ConfigError::InvalidSyntax(format!(
                "empty configuration key in '{kv}'"
            )));
        }
        let (section, key) = match lhs.split_once('.') {
            Some((sec, k)) => {
                let (sec, k) = (sec.trim(), k.trim());
                if sec.is_empty() || k.is_empty() || k.contains('.') {
                    return Err(ConfigError::UnknownKey(format!(
                        "unknown configuration key '{lhs}'"
                    )));
                }
                if !is_known_section(sec) {
                    return Err(ConfigError::UnknownKey(format!(
                        "unknown configuration section '{sec}' in '{lhs}'"
                    )));
                }
                (sec, k)
            }
            None => ("", lhs),
        };
        let val = unquote_toml_str(raw_val);
        self.apply_kv(section, key, val, true)?;
        let mut linked = LinkedKeys::default();
        linked.note(section, key);
        linked.resolve(self).map_err(ConfigError::InvalidValue)
    }

    /// First pass over TOML: apply top-level `preset` then `call_preset` so earlier keys are not
    /// overwritten (`#47`).
    fn apply_toml_presets(&mut self, toml_text: &str) -> Result<(), String> {
        let (mut section, mut preset, mut call_preset) = ("", None, None);
        for (line_idx, raw_line) in toml_text.lines().enumerate() {
            let line = raw_line.split('#').next().unwrap_or("").trim();
            if line.starts_with('[') && line.ends_with(']') {
                section = line[1..line.len() - 1].trim();
            } else if section.is_empty()
                && let Some((k, v)) = line.split_once('=')
            {
                let val = unquote_toml_str(v);
                match k.trim() {
                    "preset" => {
                        let p = PulsarPreset::parse(val).ok_or_else(|| {
                            format!("line {}: unknown preset '{val}'", line_idx + 1)
                        })?;
                        preset = Some(p);
                    }
                    "call_preset" => {
                        let cp = CallPreset::parse(val).ok_or_else(|| {
                            format!("line {}: unknown call_preset '{val}'", line_idx + 1)
                        })?;
                        call_preset = Some(cp);
                    }
                    _ => {}
                }
            }
        }
        if let Some(p) = preset {
            *self = Self::from_preset(p);
        }
        if let Some(cp) = call_preset {
            cp.apply_to_config(self);
        }
        Ok(())
    }

    fn apply_kv(
        &mut self,
        section: &str,
        key: &str,
        val: &str,
        expand_presets: bool,
    ) -> Result<(), ConfigError> {
        match (section, key) {
            ("", "preset") => {
                let p = PulsarPreset::parse(val)
                    .ok_or_else(|| ConfigError::InvalidValue(format!("unknown preset '{val}'")))?;
                if expand_presets {
                    *self = Self::from_preset(p);
                } else {
                    p.as_str().clone_into(&mut self.preset);
                }
            }
            ("", "call_preset") => {
                let cp = CallPreset::parse(val).ok_or_else(|| {
                    ConfigError::InvalidValue(format!("unknown call_preset '{val}'"))
                })?;
                if expand_presets {
                    cp.apply_to_config(self);
                } else {
                    self.call_preset = cp;
                }
            }
            ("", "seed") => self.seed = parse_u64(val)?,
            ("", "threads") => self.threads = parse_usize(val)?,
            ("align", _) => apply_align_kv(&mut self.align, key, val)?,
            ("splice_tensor", "min_anchor") => self.splice_tensor.min_anchor = parse_u16(val)?,
            ("phasing", _) => apply_phasing_kv(&mut self.phasing, key, val)?,
            ("outlier", _) => apply_outlier_kv(&mut self.outlier, key, val)?,
            ("short_vcf", _) => apply_short_vcf_kv(&mut self.short_vcf, key, val)?,
            ("fusion", _) => apply_fusion_kv(&mut self.fusion, key, val)?,
            ("splice_screen", _) => apply_splice_screen_kv(&mut self.splice_screen, key, val)?,
            _ => {
                return Err(ConfigError::UnknownKey(format!(
                    "unknown configuration key '{section}.{key}'"
                )));
            }
        }
        Ok(())
    }
}

fn is_known_section(section: &str) -> bool {
    matches!(
        section,
        "align"
            | "splice_tensor"
            | "phasing"
            | "outlier"
            | "short_vcf"
            | "fusion"
            | "splice_screen"
    )
}

fn write_opt_val<T: Copy + PartialEq + std::fmt::Display>(
    out: &mut String,
    key: &str,
    (val, def, base): (T, T, T),
) {
    if val != def || val != base {
        let _ = writeln!(out, "{key} = {val}");
    }
}

fn write_opt_f64(out: &mut String, key: &str, (val, def, base): (f64, f64, f64)) {
    if !f64_eq(val, def) || !f64_eq(val, base) {
        let _ = writeln!(out, "{key} = {val:.6}");
    }
}

fn write_align_toml(out: &mut String, a: &AlignConfig) {
    let d = AlignConfig::default();
    let _ = writeln!(out, "[align]");
    let _ = writeln!(out, "max_subs_tier0 = {}", a.max_subs_tier0);
    let _ = writeln!(out, "max_edits = {}", a.max_edits);
    let _ = writeln!(out, "max_intron_len = {}", a.max_intron_len);
    let _ = writeln!(out, "min_splice_anchor = {}", a.min_splice_anchor);
    let _ = writeln!(out, "jaccard_pseudocount = {:.6}", a.jaccard_pseudocount);
    let _ = writeln!(out, "overhang_mate_bound = {}", a.overhang_mate_bound);
    let _ = writeln!(out, "overhang_single_scan = {}", a.overhang_single_scan);
    if !a.library_strand.is_unstranded() {
        let _ = writeln!(out, "library_strand = {:?}", a.library_strand.as_str());
    }
    junction_switches::write_true_keys(
        out,
        [
            ("ase_overlap_all", a.ase_overlap_all),
            ("ase_from_calls", a.ase_from_calls),
            ("count_drop_ambiguous", a.count_drop_ambiguous),
            ("count_unique_only", a.count_unique_only),
        ],
    );
    a.junction.write_toml(out);
    let extras = [
        ("lr_snap_bp", a.lr_snap_bp, d.lr_snap_bp),
        (
            "lr_min_internal_exon",
            a.lr_min_internal_exon,
            d.lr_min_internal_exon,
        ),
        (
            "min_learn_fragments",
            u32::from(a.min_learn_fragments),
            u32::from(d.min_learn_fragments),
        ),
        (
            "min_learn_anchor",
            u32::from(a.min_learn_anchor),
            u32::from(d.min_learn_anchor),
        ),
        (
            "max_paralog_novel_nh",
            u32::from(a.max_paralog_novel_nh),
            u32::from(d.max_paralog_novel_nh),
        ),
    ];
    for (k, v, dv) in extras {
        write_opt_val(out, k, (v, dv, dv));
    }
    let _ = writeln!(out);
}

fn write_phasing_toml(out: &mut String, p: &PhasingParams, b: &PhasingParams) {
    let d = PhasingParams::default();
    let _ = writeln!(out, "[phasing]");
    let _ = writeln!(out, "min_depth = {}", p.min_depth);
    let _ = writeln!(out, "min_alt_count = {}", p.min_alt_count);
    let _ = writeln!(out, "min_af = {:.6}", p.min_af);
    let _ = writeln!(out, "max_af = {:.6}", p.max_af);
    let _ = writeln!(out, "sj_margin = {}", p.sj_margin);
    write_phasing_ext_toml(out, p, &d, b);
    let _ = writeln!(out);
}

fn write_phasing_ext_toml(
    out: &mut String,
    p: &PhasingParams,
    d: &PhasingParams,
    b: &PhasingParams,
) {
    write_opt_val(out, "min_gq", (p.min_gq, d.min_gq, b.min_gq));
    write_opt_val(
        out,
        "min_hom_depth",
        (p.min_hom_depth, d.min_hom_depth, b.min_hom_depth),
    );
    write_opt_val(
        out,
        "min_indel_alt",
        (p.min_indel_alt, d.min_indel_alt, b.min_indel_alt),
    );
    write_opt_val(
        out,
        "min_indel_gq",
        (p.min_indel_gq, d.min_indel_gq, b.min_indel_gq),
    );
    write_opt_val(out, "min_mapq", (p.min_mapq, d.min_mapq, b.min_mapq));
    write_opt_val(
        out,
        "max_hp_snv_run",
        (p.max_hp_snv_run, d.max_hp_snv_run, b.max_hp_snv_run),
    );
    if let Some(v) = p.max_flank_mismatches {
        let _ = writeln!(out, "max_flank_mismatches = {v}");
    }
    write_opt_f64(
        out,
        "min_edge_r2",
        (p.min_edge_r2, d.min_edge_r2, b.min_edge_r2),
    );
    if let Some(v) = p.allow_homopolymer_indels {
        let _ = writeln!(out, "allow_homopolymer_indels = {v}");
    }
    for (k, v, dv, bv) in [
        (
            "hap_consistency_filter",
            p.hap_consistency_filter,
            d.hap_consistency_filter,
            b.hap_consistency_filter,
        ),
        (
            "context_indel_error",
            p.context_indel_error,
            d.context_indel_error,
            b.context_indel_error,
        ),
        (
            "cigar_pileup_fallback",
            p.cigar_pileup_fallback,
            d.cigar_pileup_fallback,
            b.cigar_pileup_fallback,
        ),
    ] {
        write_opt_val(out, k, (v, dv, bv));
    }
    if let Some(plat) = p.platform {
        let _ = writeln!(out, "platform = {:?}", plat.as_str());
    }
}

fn write_outlier_toml(out: &mut String, cfg: &PulsarConfig) {
    let _ = writeln!(out, "[outlier]");
    let _ = writeln!(out, "pseudocount = {:.6}", cfg.outlier.pseudocount);
    let _ = writeln!(out, "min_coverage = {}", cfg.outlier.min_coverage);
    let _ = writeln!(
        out,
        "min_delta_jaccard = {:.6}",
        cfg.outlier.min_delta_jaccard
    );
    let _ = writeln!(out, "fdr_alpha = {:.6}", cfg.outlier.fdr_alpha);
    let _ = writeln!(out, "rho_dispersion = {:.6}", cfg.outlier.rho_dispersion);
}

fn write_short_vcf_toml(out: &mut String, s: &ShortVcfParams, b: &ShortVcfParams) {
    let d = ShortVcfParams::default();
    if s.eq_bits(&d) && s.eq_bits(b) {
        return;
    }
    let _ = writeln!(out, "\n[short_vcf]");
    write_opt_val(out, "min_depth", (s.min_depth, d.min_depth, b.min_depth));
    write_opt_val(
        out,
        "min_alt_count",
        (s.min_alt_count, d.min_alt_count, b.min_alt_count),
    );
    write_opt_f64(out, "min_af", (s.min_af, d.min_af, b.min_af));
    write_opt_val(out, "min_gq", (s.min_gq, d.min_gq, b.min_gq));
    write_opt_val(
        out,
        "min_base_qual",
        (s.min_base_qual, d.min_base_qual, b.min_base_qual),
    );
    write_opt_val(out, "min_mapq", (s.min_mapq, d.min_mapq, b.min_mapq));
    write_opt_val(out, "sj_margin", (s.sj_margin, d.sj_margin, b.sj_margin));
    for (k, v, dv, bv) in [
        ("adar_filter", s.adar_filter, d.adar_filter, b.adar_filter),
        (
            "clipped_end_filter",
            s.clipped_end_filter,
            d.clipped_end_filter,
            b.clipped_end_filter,
        ),
        (
            "hp_indel_filter",
            s.hp_indel_filter,
            d.hp_indel_filter,
            b.hp_indel_filter,
        ),
    ] {
        write_opt_val(out, k, (v, dv, bv));
    }
}

fn write_fusion_toml(out: &mut String, f: &FusionParams, b: &FusionParams) {
    let d = FusionParams::default();
    if *f == d && f == b {
        return;
    }
    let _ = writeln!(out, "\n[fusion]");
    write_opt_val(out, "min_reads", (f.min_reads, d.min_reads, b.min_reads));
    write_opt_val(
        out,
        "max_stray_anchor",
        (f.max_stray_anchor, d.max_stray_anchor, b.max_stray_anchor),
    );
    write_opt_val(
        out,
        "merge_shadows",
        (f.merge_shadows, d.merge_shadows, b.merge_shadows),
    );
}

fn write_splice_screen_toml(out: &mut String, s: &SpliceScreenParams, b: &SpliceScreenParams) {
    let d = SpliceScreenParams::default();
    if s.eq_bits(&d) && s.eq_bits(b) {
        return;
    }
    let _ = writeln!(out, "\n[splice_screen]");
    write_opt_f64(out, "max_fdr", (s.max_fdr, d.max_fdr, b.max_fdr));
    write_opt_f64(
        out,
        "min_delta_jaccard",
        (
            s.min_delta_jaccard,
            d.min_delta_jaccard,
            b.min_delta_jaccard,
        ),
    );
    write_opt_val(
        out,
        "min_coverage",
        (s.min_coverage, d.min_coverage, b.min_coverage),
    );
    write_opt_f64(
        out,
        "paralog_ambig_frac",
        (
            s.paralog_ambig_frac,
            d.paralog_ambig_frac,
            b.paralog_ambig_frac,
        ),
    );
    write_opt_val(
        out,
        "min_samples",
        (s.min_samples, d.min_samples, b.min_samples),
    );
    write_opt_val(out, "top_k", (s.top_k, d.top_k, b.top_k));
}

fn apply_align_kv(align: &mut AlignConfig, key: &str, val: &str) -> Result<(), ConfigError> {
    match key {
        "max_subs_tier0" => align.max_subs_tier0 = parse_u8(val)?,
        "max_edits" => align.max_edits = parse_u8(val)?,
        "max_intron_len" => align.max_intron_len = parse_u32(val)?,
        "min_splice_anchor" => align.min_splice_anchor = parse_u16(val)?,
        "jaccard_pseudocount" => align.jaccard_pseudocount = parse_f64(val)?,
        "overhang_mate_bound" => align.overhang_mate_bound = parse_bool(val)?,
        "overhang_single_scan" => align.overhang_single_scan = parse_bool(val)?,
        "ase_overlap_all" => align.ase_overlap_all = parse_bool(val)?,
        "ase_from_calls" => align.ase_from_calls = parse_bool(val)?,
        "library_strand" => {
            align.library_strand = LibraryStrand::parse(val).ok_or_else(|| {
                ConfigError::InvalidValue("library_strand must be none|forward|reverse".to_owned())
            })?;
        }
        "count_drop_ambiguous" => align.count_drop_ambiguous = parse_bool(val)?,
        "count_unique_only" => align.count_unique_only = parse_bool(val)?,
        "lr_snap_bp" => align.lr_snap_bp = parse_u32(val)?,
        "lr_min_internal_exon" => align.lr_min_internal_exon = parse_u32(val)?,
        "min_learn_fragments" => align.min_learn_fragments = parse_u16(val)?,
        "min_learn_anchor" => align.min_learn_anchor = parse_u16(val)?,
        "max_paralog_novel_nh" => align.max_paralog_novel_nh = parse_u8(val)?,
        _ if align.junction.apply_kv(key, val, 0).map_err(|e| {
            ConfigError::InvalidValue(e.trim_start_matches("line 0: ").to_owned())
        })? => {}
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'align.{key}'"
            )));
        }
    }
    Ok(())
}

fn apply_phasing_kv(phasing: &mut PhasingParams, key: &str, val: &str) -> Result<(), ConfigError> {
    match key {
        "min_depth" => phasing.min_depth = parse_u32(val)?,
        "min_alt_count" => phasing.min_alt_count = parse_u32(val)?,
        "min_af" => phasing.min_af = parse_f64(val)?,
        "max_af" => phasing.max_af = parse_f64(val)?,
        "sj_margin" => phasing.sj_margin = parse_u32(val)?,
        "min_gq" => phasing.min_gq = parse_u8(val)?,
        "min_hom_depth" => phasing.min_hom_depth = parse_u32(val)?,
        "min_indel_alt" => phasing.min_indel_alt = parse_u32(val)?,
        "min_indel_gq" => phasing.min_indel_gq = parse_u8(val)?,
        "min_mapq" => phasing.min_mapq = parse_u8(val)?,
        "max_hp_snv_run" => phasing.max_hp_snv_run = parse_u8(val)?,
        "max_flank_mismatches" => phasing.max_flank_mismatches = parse_opt_u8(val)?,
        "min_edge_r2" => phasing.min_edge_r2 = parse_unit_f64(val)?,
        "allow_homopolymer_indels" => phasing.allow_homopolymer_indels = parse_opt_bool(val)?,
        "hap_consistency_filter" => phasing.hap_consistency_filter = parse_bool(val)?,
        "context_indel_error" => phasing.context_indel_error = parse_bool(val)?,
        "cigar_pileup_fallback" => phasing.cigar_pileup_fallback = parse_bool(val)?,
        "platform" => phasing.platform = parse_opt_platform(val)?,
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'phasing.{key}'"
            )));
        }
    }
    Ok(())
}

fn apply_outlier_kv(
    outlier: &mut super::OutlierParams,
    key: &str,
    val: &str,
) -> Result<(), ConfigError> {
    match key {
        "pseudocount" => outlier.pseudocount = parse_f64(val)?,
        "min_coverage" => outlier.min_coverage = parse_u32(val)?,
        "min_delta_jaccard" => outlier.min_delta_jaccard = parse_f64(val)?,
        "fdr_alpha" => outlier.fdr_alpha = parse_f64(val)?,
        "rho_dispersion" => outlier.rho_dispersion = parse_f64(val)?,
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'outlier.{key}'"
            )));
        }
    }
    Ok(())
}

fn apply_short_vcf_kv(s: &mut ShortVcfParams, key: &str, val: &str) -> Result<(), ConfigError> {
    match key {
        "min_depth" => s.min_depth = parse_u32(val)?,
        "min_alt_count" => s.min_alt_count = parse_u32(val)?,
        "min_af" => s.min_af = parse_unit_f64(val)?,
        "min_gq" => s.min_gq = parse_u8(val)?,
        "min_base_qual" => s.min_base_qual = parse_u8(val)?,
        "min_mapq" => s.min_mapq = parse_u8(val)?,
        "sj_margin" => s.sj_margin = parse_u32(val)?,
        "adar_filter" => s.adar_filter = parse_bool(val)?,
        "clipped_end_filter" => s.clipped_end_filter = parse_bool(val)?,
        "hp_indel_filter" => s.hp_indel_filter = parse_bool(val)?,
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'short_vcf.{key}'"
            )));
        }
    }
    Ok(())
}

fn apply_fusion_kv(f: &mut FusionParams, key: &str, val: &str) -> Result<(), ConfigError> {
    match key {
        "min_reads" => f.min_reads = parse_usize(val)?,
        "max_stray_anchor" => f.max_stray_anchor = parse_u32(val)?,
        "merge_shadows" => f.merge_shadows = parse_bool(val)?,
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'fusion.{key}'"
            )));
        }
    }
    Ok(())
}

fn apply_splice_screen_kv(
    s: &mut SpliceScreenParams,
    key: &str,
    val: &str,
) -> Result<(), ConfigError> {
    match key {
        "max_fdr" => s.max_fdr = parse_unit_f64(val)?,
        "min_delta_jaccard" => s.min_delta_jaccard = parse_unit_f64(val)?,
        "min_coverage" => s.min_coverage = parse_u32(val)?,
        "paralog_ambig_frac" => s.paralog_ambig_frac = parse_unit_f64(val)?,
        "min_samples" => s.min_samples = parse_usize(val)?,
        "top_k" => s.top_k = parse_usize(val)?,
        _ => {
            return Err(ConfigError::UnknownKey(format!(
                "unknown key 'splice_screen.{key}'"
            )));
        }
    }
    Ok(())
}

fn unquote_toml_str(v: &str) -> &str {
    v.trim().trim_matches(|c| c == '"' || c == '\'')
}

fn parse_u8(v: &str) -> Result<u8, ConfigError> {
    v.parse::<u8>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid u8 '{v}': {e}")))
}
fn parse_u16(v: &str) -> Result<u16, ConfigError> {
    v.parse::<u16>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid u16 '{v}': {e}")))
}
fn parse_u32(v: &str) -> Result<u32, ConfigError> {
    v.parse::<u32>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid u32 '{v}': {e}")))
}
fn parse_u64(v: &str) -> Result<u64, ConfigError> {
    v.parse::<u64>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid u64 '{v}': {e}")))
}
fn parse_usize(v: &str) -> Result<usize, ConfigError> {
    v.parse::<usize>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid usize '{v}': {e}")))
}
fn parse_bool(v: &str) -> Result<bool, ConfigError> {
    v.parse::<bool>()
        .map_err(|e| ConfigError::InvalidValue(format!("invalid bool '{v}': {e}")))
}
fn parse_f64(v: &str) -> Result<f64, ConfigError> {
    v.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite() && *x >= 0.0)
        .ok_or_else(|| ConfigError::InvalidValue(format!("invalid non-negative finite f64 '{v}'")))
}
fn parse_unit_f64(v: &str) -> Result<f64, ConfigError> {
    v.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite() && (0.0..=1.0).contains(x))
        .ok_or_else(|| {
            ConfigError::InvalidValue(format!("expected finite f64 in [0, 1], got '{v}'"))
        })
}
fn parse_opt_u8(v: &str) -> Result<Option<u8>, ConfigError> {
    if matches!(v, "none" | "auto") {
        Ok(None)
    } else {
        parse_u8(v).map(Some)
    }
}
fn parse_opt_bool(v: &str) -> Result<Option<bool>, ConfigError> {
    if matches!(v, "none" | "auto") {
        Ok(None)
    } else {
        parse_bool(v).map(Some)
    }
}
fn parse_opt_platform(v: &str) -> Result<Option<LongReadPlatform>, ConfigError> {
    if matches!(v, "none" | "auto") {
        Ok(None)
    } else {
        LongReadPlatform::from_preset_str(v)
            .map(Some)
            .ok_or_else(|| {
                ConfigError::InvalidValue(format!(
                    "platform must be hifi|ont-cdna|ont-drna|none, got '{v}'"
                ))
            })
    }
}

/// Line-numbered boolean parser for sibling `junction_switches.rs`.
pub(super) fn parse_bool_line(v: &str, line: usize) -> Result<bool, String> {
    v.parse::<bool>()
        .map_err(|e| format!("line {line}: invalid bool '{v}': {e}"))
}
