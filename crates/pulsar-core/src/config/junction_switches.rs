//! Junction-recall switches (`#365`), all off by default: off leaves every output byte-identical,
//! and a switch is written to `<out>.config.toml` / the provenance only when on.

use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

/// TOML `align.<key>`, env `PULSAR_<KEY>=0|1` (env overrides `--config`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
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
    /// `align.junction_exact_annot`.
    #[serde(
        rename = "junction_exact_annot",
        default,
        skip_serializing_if = "is_off"
    )]
    pub exact_annot: bool,
    /// Long reads: soft-clip the shorter side of a 1-read non-canonical novel junction with no
    /// supported or annotated junction within 10 bp. `align.junction_drop_lone_noncanon`.
    #[serde(
        rename = "junction_drop_lone_noncanon",
        default,
        skip_serializing_if = "is_off"
    )]
    pub drop_lone_noncanon: bool,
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
    pub fn slots(&mut self) -> [(&'static str, &'static str, &mut bool); 3] {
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
            (
                "junction_drop_lone_noncanon",
                "PULSAR_JUNCTION_DROP_LONE_NONCANON",
                &mut self.drop_lone_noncanon,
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

    /// Append the switches that are on (`key = true`) to the canonical TOML.
    pub(super) fn write_toml(mut self, out: &mut String) {
        write_true_keys(out, self.slots().map(|(k, _, slot)| (k, *slot)));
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

    /// Off by default and absent from the canonical TOML and JSON; on round-trips through both.
    #[test]
    fn junction_switches_default_off_and_round_trip_on() {
        let def = PulsarConfig::default();
        let json = serde_json::to_string(&def.align).unwrap_or_default();
        assert!(!def.to_toml_string().contains("junction_") && !json.contains("junction_"));
        let mut on = PulsarConfig::default();
        let toml = "[align]\njunction_neutral_rank = true\njunction_exact_annot = true\n\
                    junction_drop_lone_noncanon = true\n";
        assert!(on.apply_toml_str(toml).is_ok());
        let j = on.align.junction;
        assert!(j.neutral_rank && j.exact_annot && j.drop_lone_noncanon);
        let mut back = PulsarConfig::default();
        assert!(back.apply_toml_str(&on.to_toml_string()).is_ok());
        assert_eq!(back.align.junction, j);
        let json = serde_json::to_string(&on.align).unwrap_or_default();
        assert!(json.contains("\"junction_exact_annot\":true"));
        assert!(
            serde_json::from_str::<crate::config::AlignConfig>(&json)
                .is_ok_and(|a| a.junction == j)
        );
        assert!(
            back.apply_toml_str("[align]\njunction_exact_annot = 1\n")
                .is_err()
        );
    }
}
