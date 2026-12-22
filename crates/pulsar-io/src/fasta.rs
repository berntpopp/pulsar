//! Streaming plain and `.fa.gz` FASTA reference loader.

use std::path::Path;

use pulsar_core::aligner::{IndexContig, IndexedChrom};
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

/// Single reference chromosome / contig sequence loaded from FASTA.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FastaContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Borrowed view of a reference chromosome's name and ASCII base sequence.
pub trait ContigView: Sync {
    /// Chromosome / contig name (`chr1`, etc.).
    fn contig_name(&self) -> &str;
    /// Uppercase ASCII nucleotide sequence (`A`, `C`, `G`, `T`, `N`).
    fn contig_seq(&self) -> &[u8];
    /// Precomputed `GA4GH` `@SQ DS:` curie, if any (`None` = hash `contig_seq`).
    fn contig_sq_curie(&self) -> Option<&str> {
        None
    }
}

impl ContigView for FastaContig {
    #[inline]
    fn contig_name(&self) -> &str {
        &self.name
    }
    #[inline]
    fn contig_seq(&self) -> &[u8] {
        &self.seq
    }
}

impl ContigView for IndexContig {
    #[inline]
    fn contig_name(&self) -> &str {
        &self.name
    }
    #[inline]
    fn contig_seq(&self) -> &[u8] {
        &self.seq
    }
}

impl ContigView for IndexedChrom {
    #[inline]
    fn contig_name(&self) -> &str {
        &self.name
    }
    #[inline]
    fn contig_seq(&self) -> &[u8] {
        &self.ref_seq
    }
    #[inline]
    fn contig_sq_curie(&self) -> Option<&str> {
        self.sq_curie.as_deref()
    }
}

/// Read all contigs from a plain or `.gz` FASTA file, normalizing bases to uppercase ASCII.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure, a malformed FASTA header, or an empty or repeated contig.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaContig>, IoError> {
    read_fasta_where(path, |_| true)
}

/// [`read_fasta`] of the contigs whose name passes `keep`; the others may be empty or repeated.
///
/// # Errors
/// See [`read_fasta`].
pub fn read_fasta_where(
    path: &Path,
    keep: impl Fn(&str) -> bool,
) -> Result<Vec<FastaContig>, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = Vec::with_capacity(256);
    let mut contigs: Vec<FastaContig> = Vec::new();

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            break;
        }
        let trimmed = trim_ascii_end(&line);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed[0] == b'>' {
            let header = &trimmed[1..];
            let name_end = header
                .iter()
                .position(u8::is_ascii_whitespace)
                .unwrap_or(header.len());
            if name_end == 0 {
                return Err(IoError::Parse {
                    path: path.to_path_buf(),
                    detail: "empty contig name in FASTA '>' header".to_owned(),
                });
            }
            if let Some(prev) = contigs.last_mut() {
                prev.seq.shrink_to_fit();
            }
            let name = String::from_utf8_lossy(&header[..name_end]).into_owned();
            contigs.push(FastaContig {
                name,
                seq: Vec::new(),
            });
        } else if let Some(cur) = contigs.last_mut() {
            cur.seq.extend(trimmed.iter().map(u8::to_ascii_uppercase));
        } else {
            return Err(IoError::Parse {
                path: path.to_path_buf(),
                detail: "FASTA sequence line encountered before first '>' header".to_owned(),
            });
        }
    }
    if let Some(last) = contigs.last_mut() {
        last.seq.shrink_to_fit();
    }
    let read = contigs.len();
    contigs.retain(|c| keep(&c.name));
    match contig_error(&contigs, read) {
        Some(detail) => Err(IoError::Parse {
            path: path.to_path_buf(),
            detail,
        }),
        None => Ok(contigs),
    }
}

/// Why the contigs cannot be written as a SAM header: `SN` must be unique and `LN` at least 1.
/// `read` is their number before the filter.
fn contig_error(contigs: &[FastaContig], read: usize) -> Option<String> {
    if contigs.is_empty() && read > 0 {
        return Some("no contig is left by the contig filter (--primary-only)".to_owned());
    }
    if contigs.is_empty() {
        return Some("FASTA file contains no contigs".to_owned());
    }
    let mut seen = FxHashSet::default();
    contigs.iter().find_map(|c| {
        if !seen.insert(c.name.as_str()) {
            Some(format!("two contigs are named '{}'", c.name))
        } else if c.seq.is_empty() {
            Some(format!("contig '{}' has no sequence", c.name))
        } else {
            None
        }
    })
}

#[inline]
pub(crate) fn trim_ascii_end(mut buf: &[u8]) -> &[u8] {
    while let Some(&last) = buf.last() {
        if last == b'\n' || last == b'\r' || last == b' ' || last == b'\t' {
            buf = &buf[..buf.len() - 1];
        } else {
            break;
        }
    }
    buf
}

#[cfg(test)]
mod tests {
    use super::*;

    /// IO-14: both gave an invalid SAM header (`SN` twice, `LN:0`).
    #[test]
    fn repeated_and_empty_contigs_are_refused() {
        let p = std::env::temp_dir().join(format!("pulsar_fa_{}.fa", std::process::id()));
        for (text, want) in [
            (">a\nAC\n>a x\nGT\n", "two contigs are named 'a'"),
            (">a\nAC\n>b\n>c\nGT\n", "contig 'b' has no sequence"),
            ("\n", "contains no contigs"),
        ] {
            let _ = std::fs::write(&p, text);
            let err = read_fasta(&p).err().map(|e| e.to_string());
            assert!(err.is_some_and(|e| e.contains(want)), "{want}");
        }
        // IO-R4: contigs that the filter drops are not checked.
        let _ = std::fs::write(&p, ">a\nAC\n>b_alt\n>b_alt\n");
        let kept = read_fasta_where(&p, |c| c == "a").unwrap_or_default();
        assert_eq!(
            (kept.len(), kept.first().map(|c| c.seq.len())),
            (1, Some(2))
        );
        let none = read_fasta_where(&p, |_| false).err().map(|e| e.to_string());
        assert!(none.is_some_and(|e| e.contains("no contig is left")));
        let _ = std::fs::remove_file(&p);
    }
}
