//! Library strandedness (`align.library_strand`, `--library-strand`, `#368`).

use serde::{Deserialize, Serialize};

use crate::splicing::SpliceStrand;

/// Which strand read 1 comes from relative to the transcript (`none|forward|reverse`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum LibraryStrand {
    /// Unstranded: a fragment may count for a gene on either strand.
    #[default]
    #[serde(rename = "none")]
    Unstranded,
    /// Read 1 is sense to the transcript (e.g. ligation-based stranded protocols).
    Forward,
    /// Read 1 is antisense to the transcript (dUTP-stranded protocols).
    Reverse,
}

impl LibraryStrand {
    /// Parse `none|forward|reverse` from the CLI or TOML.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim() {
            "none" => Some(Self::Unstranded),
            "forward" => Some(Self::Forward),
            "reverse" => Some(Self::Reverse),
            _ => None,
        }
    }

    /// Canonical lowercase name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Unstranded => "none",
            Self::Forward => "forward",
            Self::Reverse => "reverse",
        }
    }

    #[expect(
        clippy::trivially_copy_pass_by_ref,
        reason = "serde skip_serializing_if"
    )]
    pub(super) const fn is_unstranded(&self) -> bool {
        matches!(self, Self::Unstranded)
    }

    /// Transcript strand of a fragment whose read 1 aligned reverse-complemented (`read1_rc`).
    #[must_use]
    pub const fn transcript_strand(self, read1_rc: bool) -> SpliceStrand {
        match (self, read1_rc) {
            (Self::Unstranded, _) => SpliceStrand::Unknown,
            (Self::Forward, false) | (Self::Reverse, true) => SpliceStrand::Forward,
            (Self::Forward, true) | (Self::Reverse, false) => SpliceStrand::Reverse,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::PulsarConfig;

    /// `library_strand = none` (default) is absent from the canonical TOML and the provenance
    /// JSON, so default runs keep their config hash; `reverse` round-trips.
    #[test]
    fn library_strand_default_is_invisible_and_reverse_round_trips() {
        let def = PulsarConfig::default();
        let def_toml = def.to_toml_string();
        assert!(!def_toml.contains("library_strand") && !def_toml.contains("count_"));
        let json = serde_json::to_string(&def).unwrap_or_default();
        assert!(!json.contains("library_strand") && json.contains("overhang_single_scan"));
        assert!(!json.contains("count_"));
        let mut rev = PulsarConfig::default();
        let toml = "[align]\nlibrary_strand = \"reverse\"\ncount_unique_only = true\n";
        assert!(rev.apply_toml_str(toml).is_ok());
        let mut back = PulsarConfig::default();
        assert!(back.apply_toml_str(&rev.to_toml_string()).is_ok());
        assert_eq!(back.align.library_strand, LibraryStrand::Reverse);
        assert!(back.align.count_unique_only && !back.align.count_drop_ambiguous);
        assert!(
            back.apply_toml_str("[align]\nlibrary_strand = both\n")
                .is_err()
        );
    }

    /// dUTP (`reverse`): read 1 on `+` means a `-` transcript; `forward` is the opposite.
    #[test]
    fn transcript_strand_follows_read1_orientation() {
        use SpliceStrand::{Forward as F, Reverse as R, Unknown as U};
        let t = |l: LibraryStrand, rc| l.transcript_strand(rc);
        assert_eq!(t(LibraryStrand::Reverse, false), R);
        assert_eq!(t(LibraryStrand::Reverse, true), F);
        assert_eq!(t(LibraryStrand::Forward, false), F);
        assert_eq!(t(LibraryStrand::Forward, true), R);
        assert_eq!(t(LibraryStrand::Unstranded, true), U);
    }
}
