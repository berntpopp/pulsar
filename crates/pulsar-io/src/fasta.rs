//! Streaming plain and `.fa.gz` FASTA reference loader.

use std::io::{BufRead, BufReader};
use std::path::Path;

use pulsar_core::aligner::{IndexContig, IndexedChrom};
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

const FASTA_BUF_BYTES: usize = 4 << 20;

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
    let reader = BufReader::with_capacity(FASTA_BUF_BYTES, open_maybe_gzip(path)?);
    parse_fasta_streaming(reader, path, keep)
}

struct FastaState<F> {
    keep: F,
    contigs: Vec<FastaContig>,
    read: usize,
    keeping: bool,
    at_line_start: bool,
    in_header: bool,
    hdr_buf: Vec<u8>,
    pending_ws: Vec<u8>,
}

impl<F: Fn(&str) -> bool> FastaState<F> {
    fn finish_header(&mut self, raw: &[u8], path: &Path) -> Result<(), IoError> {
        let header = trim_ascii_end(raw);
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
        if self.keeping
            && let Some(prev) = self.contigs.last_mut()
        {
            prev.seq.shrink_to_fit();
        }
        let name = String::from_utf8_lossy(&header[..name_end]).into_owned();
        self.read += 1;
        self.keeping = (self.keep)(&name);
        if self.keeping {
            self.contigs.push(FastaContig {
                name,
                seq: Vec::new(),
            });
        }
        Ok(())
    }

    fn append_seq_segment(&mut self, raw: &[u8], path: &Path, eol: bool) -> Result<(), IoError> {
        let body = trim_ascii_end(raw);
        let ws = &raw[body.len()..];
        if !body.is_empty() {
            if self.read == 0 {
                return Err(IoError::Parse {
                    path: path.to_path_buf(),
                    detail: "FASTA sequence line encountered before first '>' header".to_owned(),
                });
            }
            if self.keeping
                && let Some(cur) = self.contigs.last_mut()
            {
                let start = cur.seq.len();
                cur.seq.reserve(self.pending_ws.len() + body.len());
                cur.seq.extend_from_slice(&self.pending_ws);
                cur.seq.extend_from_slice(body);
                cur.seq[start..].make_ascii_uppercase();
            }
            self.pending_ws.clear();
        }
        if eol {
            self.pending_ws.clear();
            self.at_line_start = true;
        } else {
            self.pending_ws.extend_from_slice(ws);
            if !raw.is_empty() {
                self.at_line_start = false;
            }
        }
        Ok(())
    }

    fn feed(&mut self, buf: &[u8], path: &Path) -> Result<(), IoError> {
        let mut pos = 0usize;
        while pos < buf.len() {
            let rest = &buf[pos..];
            let nl = rest.iter().position(|&b| b == b'\n');
            if self.in_header {
                let end = nl.unwrap_or(rest.len());
                self.hdr_buf.extend_from_slice(&rest[..end]);
                pos += end + usize::from(nl.is_some());
                if nl.is_some() {
                    let hdr = std::mem::take(&mut self.hdr_buf);
                    self.finish_header(&hdr, path)?;
                    self.hdr_buf = hdr;
                    self.hdr_buf.clear();
                    self.in_header = false;
                    self.at_line_start = true;
                }
            } else if let Some(i) = nl {
                let line = &rest[..i];
                if self.at_line_start && line.first() == Some(&b'>') {
                    self.finish_header(&line[1..], path)?;
                } else {
                    self.append_seq_segment(line, path, true)?;
                }
                pos += i + 1;
            } else if self.at_line_start && rest[0] == b'>' {
                self.hdr_buf.clear();
                self.hdr_buf.extend_from_slice(&rest[1..]);
                self.in_header = true;
                pos = buf.len();
            } else {
                self.append_seq_segment(rest, path, false)?;
                pos = buf.len();
            }
        }
        Ok(())
    }
}

fn parse_fasta_streaming<R: BufRead>(
    mut reader: R,
    path: &Path,
    keep: impl Fn(&str) -> bool,
) -> Result<Vec<FastaContig>, IoError> {
    let mut state = FastaState {
        keep,
        contigs: Vec::new(),
        read: 0,
        keeping: false,
        at_line_start: true,
        in_header: false,
        hdr_buf: Vec::new(),
        pending_ws: Vec::new(),
    };
    loop {
        let n = {
            let buf = reader.fill_buf().map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
            if buf.is_empty() {
                break;
            }
            state.feed(buf, path)?;
            buf.len()
        };
        reader.consume(n);
    }
    if state.in_header {
        let hdr = std::mem::take(&mut state.hdr_buf);
        state.finish_header(&hdr, path)?;
    }
    if let Some(last) = state.contigs.last_mut() {
        last.seq.shrink_to_fit();
    }
    match contig_error(&state.contigs, state.read) {
        Some(detail) => Err(IoError::Parse {
            path: path.to_path_buf(),
            detail,
        }),
        None => Ok(state.contigs),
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

    #[test]
    fn streaming_parser_matches_across_arbitrary_chunk_boundaries() {
        let fasta =
            b"   \r\n>chr1 desc here\r\nacgt  \r\nTGCA\t\n>skip_me\nNNNN\n>chr2\nac gt \r\n>chr3";
        for cap in [1usize, 2, 3, 5, 7, 13, 64] {
            let reader = BufReader::with_capacity(cap, &fasta[..]);
            let got =
                parse_fasta_streaming(reader, Path::new("t.fa"), |c| c != "skip_me" && c != "chr3")
                    .expect("valid filtered fasta");
            assert_eq!(got.len(), 2, "cap {cap}");
            assert_eq!(
                (got[0].name.as_str(), got[0].seq.as_slice()),
                ("chr1", b"ACGTTGCA".as_slice())
            );
            assert_eq!(
                (got[1].name.as_str(), got[1].seq.as_slice()),
                ("chr2", b"AC GT".as_slice())
            );

            let err = parse_fasta_streaming(
                BufReader::with_capacity(cap, &b"  >chr1\nAC\n"[..]),
                Path::new("t.fa"),
                |_| true,
            )
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
            assert!(err.contains("before first '>' header"), "cap {cap}: {err}");

            let err2 = parse_fasta_streaming(
                BufReader::with_capacity(cap, &b">  \nAC\n"[..]),
                Path::new("t.fa"),
                |_| true,
            )
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
            assert!(err2.contains("empty contig name"), "cap {cap}: {err2}");
        }
    }
}
