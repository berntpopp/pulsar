//! TOML keys that set one quantity in two sections.

use super::PulsarConfig;

/// Keys of one TOML text that name the same quantity in two sections.
#[derive(Default)]
pub(super) struct LinkedKeys {
    /// `align.min_splice_anchor`, `splice_tensor.min_anchor`.
    anchor: (bool, bool),
    /// `align.jaccard_pseudocount`, `outlier.pseudocount`.
    pseudocount: (bool, bool),
}

impl LinkedKeys {
    pub(super) fn note(&mut self, section: &str, key: &str) {
        match (section, key) {
            ("align", "min_splice_anchor") => self.anchor.0 = true,
            ("splice_tensor", "min_anchor") => self.anchor.1 = true,
            ("align", "jaccard_pseudocount") => self.pseudocount.0 = true,
            ("outlier", "pseudocount") => self.pseudocount.1 = true,
            _ => {}
        }
    }

    /// One anchor length governs both the aligner and the splice counts: a single given key sets
    /// both, two different values are an error. `outlier.pseudocount` alone also sets the one
    /// `align` uses for its Jaccard table; with both given, each keeps its own.
    pub(super) fn resolve(&self, cfg: &mut PulsarConfig) -> Result<(), String> {
        let (align, tensor) = (
            &mut cfg.align.min_splice_anchor,
            &mut cfg.splice_tensor.min_anchor,
        );
        match self.anchor {
            (true, true) if align != tensor => {
                return Err(format!(
                    "align.min_splice_anchor = {align} contradicts splice_tensor.min_anchor = \
                     {tensor}: both set the minimum splice overhang, give one of them"
                ));
            }
            (true, _) => *tensor = *align,
            (false, true) => *align = *tensor,
            (false, false) => {}
        }
        if self.pseudocount == (false, true) {
            cfg.align.jaccard_pseudocount = cfg.outlier.pseudocount;
        }
        Ok(())
    }
}
