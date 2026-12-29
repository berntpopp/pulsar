//! Per-junction fragment counts.

use std::ops::AddAssign;

use serde::{Deserialize, Serialize};

use super::HaplotypeTag;

/// Accumulated fragment-level counts for a single [`super::PackedJunctionKey`].
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionAcc {
    /// Deduplicated fragment split count (`n_{d,a}`).
    pub split: u32,
    /// Fragments of `split` that fit another locus equally well.
    pub ambiguous: u32,
    /// Fragments phased to `ALT` (`H1`).
    pub h1_alt: u32,
    /// Fragments phased to `REF` (`H2`).
    pub h2_ref: u32,
}

impl JunctionAcc {
    /// `n` fragments of haplotype `hap`.
    pub(super) fn hits(n: u32, hap: HaplotypeTag, ambiguous: bool) -> Self {
        let count_if = |yes: bool| if yes { n } else { 0 };
        Self {
            split: n,
            ambiguous: count_if(ambiguous),
            h1_alt: count_if(hap == HaplotypeTag::AltH1),
            h2_ref: count_if(hap == HaplotypeTag::RefH2),
        }
    }
}

impl AddAssign for JunctionAcc {
    fn add_assign(&mut self, o: Self) {
        self.split += o.split;
        self.ambiguous += o.ambiguous;
        self.h1_alt += o.h1_alt;
        self.h2_ref += o.h2_ref;
    }
}
