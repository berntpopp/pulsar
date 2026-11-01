//! Plain and `.vcf.gz` variant loader partitioning biallelic SNPs and indels.

use std::path::Path;

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

/// Single normalized VCF indel or multi-nucleotide variant (`0`-based coordinate).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct VcfVariant {
    pub chrom: String,
    pub pos_0b: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
}

/// Partitioned variant set ready for `RefAltCacheBlock` SNP bitplanes and `CsrBubbleNode` indels.
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct VcfVariantSet {
    /// Per-chromosome `(pos_0b, ref_base, alt_base)` SNP list.
    pub snps_by_chrom: FxHashMap<String, Vec<(u32, u8, u8)>>,
    /// Per-chromosome indels (`|REF| != |ALT|`).
    pub indels_by_chrom: FxHashMap<String, Vec<VcfVariant>>,
}

/// Load SNPs and indels from a plain or `.vcf.gz` file.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure.
pub fn read_vcf_variants(path: &Path) -> Result<VcfVariantSet, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let mut set = VcfVariantSet::default();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_vcf_row(trimmed, &mut set);
    }
    Ok(set)
}

fn parse_vcf_row(row: &str, set: &mut VcfVariantSet) {
    let mut cols = row.splitn(6, '\t');
    let (Some(chrom), Some(pos_str), Some(_id), Some(ref_s), Some(alt_s)) = (
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
    ) else {
        return;
    };
    let Ok(pos_1b) = pos_str.parse::<u32>() else {
        return;
    };
    if pos_1b == 0 {
        return;
    }
    let pos_0b = pos_1b - 1;
    let first_alt = alt_s.split(',').next().unwrap_or("");
    let r_bytes = ref_s.as_bytes();
    let a_bytes = first_alt.as_bytes();
    if r_bytes.is_empty() || a_bytes.is_empty() || a_bytes[0] == b'<' || a_bytes[0] == b'*' {
        return;
    }

    if r_bytes.len() == 1 && a_bytes.len() == 1 {
        set.snps_by_chrom
            .entry(chrom.to_owned())
            .or_default()
            .push((
                pos_0b,
                r_bytes[0].to_ascii_uppercase(),
                a_bytes[0].to_ascii_uppercase(),
            ));
    } else {
        set.indels_by_chrom
            .entry(chrom.to_owned())
            .or_default()
            .push(VcfVariant {
                chrom: chrom.to_owned(),
                pos_0b,
                ref_allele: r_bytes.iter().map(u8::to_ascii_uppercase).collect(),
                alt_allele: a_bytes.iter().map(u8::to_ascii_uppercase).collect(),
            });
    }
}
