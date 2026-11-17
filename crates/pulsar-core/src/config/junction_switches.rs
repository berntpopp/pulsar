//! Junction-recall switches (`#365`). `junction_neutral_rank` is off by default and written to
//! `<out>.config.toml` / the provenance only when on; `junction_exact_annot` is on by default
//! (v0.22) and always written, so an explicit `false` round-trips and changes the config hash.

use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

/// TOML `align.<key>`, env `PULSAR_<KEY>=0|1` (env overrides `--config`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionSwitches {
    /// Long reads: rank candidate loci and compute `MAPQ` with every intron at the novel cost, so an
    /// annotated paralog no longer out-scores the true unannotated gene; the GTF discount still
    /// picks the path within a locus. `align.junction_neutral_rank`.
    #[serde(
        rename = "junction_neutral_rank",
        default,
        skip_serializing_if = "is_off"
    )]
    pub neutral_rank: bool,
    /// Short reads: an annotated/learned overhang hit blocks the de novo junction search only when
    /// it has 0 edits (1 otherwise), and an exact strict-canonical de novo overhang pays a penalty of
    /// 1 (2 otherwise), so it ties a 1-mismatch annotated one and wins on substitutions.
    /// `align.junction_exact_annot`, on by default (v0.22).
    #[serde(rename = "junction_exact_annot", default = "super::default_on")]
    pub exact_annot: bool,
}

impl Default for JunctionSwitches {
    fn default() -> Self {
        Self {
            neutral_rank: false,
            exact_annot: true,
        }
    }
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if"
)]
const fn is_off(v: &bool) -> bool {
    !*v
}

impl JunctionSwitches {
    /// `(TOML key, env var, slot)` of every switch.
    pub fn slots(&mut self) -> [(&'static str, &'static str, &mut bool); 2] {
        [
            (
                "junction_neutral_rank",
                "PULSAR_JUNCTION_NEUTRAL_RANK",
                &mut self.neutral_rank,
            ),
            (
                "junction_exact_annot",
                "PULSAR_JUNCTION_EXACT_ANNOT",
                &mut self.exact_annot,
            ),
        ]
    }

    /// Set `key` from TOML; `Ok(false)` when `key` is not a junction switch.
    pub(super) fn apply_kv(&mut self, key: &str, val: &str, line: usize) -> Result<bool, String> {
        for (k, _, slot) in self.slots() {
            if k == key {
                *slot = super::parse_bool(val, line)?;
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Append the switches to the canonical TOML: `neutral_rank` only when on, `exact_annot` always.
    pub(super) fn write_toml(self, out: &mut String) {
        write_true_keys(out, [("junction_neutral_rank", self.neutral_rank)]);
        let _ = writeln!(out, "junction_exact_annot = {}", self.exact_annot);
    }
}

/// Append `key = true` for each switch that is on; switches that are off are not written.
pub(super) fn write_true_keys<'a>(
    out: &mut String,
    keys: impl IntoIterator<Item = (&'a str, bool)>,
) {
    for (k, _) in keys.into_iter().filter(|&(_, on)| on) {
        let _ = writeln!(out, "{k} = true");
    }
}

#[cfg(test)]
mod tests {
    use crate::config::PulsarConfig;

    /// `neutral_rank` is off by default and absent from the canonical TOML and JSON; `exact_annot`
    /// is on by default and always written; both settings of each round-trip through both.
    #[test]
    fn junction_switches_defaults_and_round_trip() {
        let def = PulsarConfig::default();
        let json = serde_json::to_string(&def.align).unwrap_or_default();
        let toml = def.to_toml_string();
        assert!(!toml.contains("junction_neutral_rank") && !json.contains("junction_neutral"));
        assert!(toml.contains("junction_exact_annot = true\n"));
        assert!(json.contains("\"junction_exact_annot\":true"));
        for (nr, ea) in [(true, true), (false, false), (true, false)] {
            let mut cfg = PulsarConfig::default();
            let src =
                format!("[align]\njunction_neutral_rank = {nr}\njunction_exact_annot = {ea}\n");
            assert!(cfg.apply_toml_str(&src).is_ok());
            let j = cfg.align.junction;
            assert!(j.neutral_rank == nr && j.exact_annot == ea);
            let mut back = PulsarConfig::default();
            assert!(back.apply_toml_str(&cfg.to_toml_string()).is_ok());
            assert_eq!(back.align.junction, j);
            assert_ne!(
                cfg.to_toml_string(),
                toml,
                "the config hash must see the setting"
            );
            let json = serde_json::to_string(&cfg.align).unwrap_or_default();
            assert!(
                serde_json::from_str::<crate::config::AlignConfig>(&json)
                    .is_ok_and(|a| a.junction == j)
            );
        }
        let mut back = PulsarConfig::default();
        assert!(
            back.apply_toml_str("[align]\njunction_exact_annot = 1\n")
                .is_err()
        );
    }
}
