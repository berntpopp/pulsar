//! Paired-end plain and `.fastq.gz` reader packing directly into [`PackedRead2Bit`].

use std::io::BufRead;
use std::path::Path;

use pulsar_core::seq::PackedRead2Bit;

use crate::error::{IoError, open_maybe_gzip};
use crate::fasta::trim_ascii_end;

/// Single packed paired-end fragment (`R1`, `R2`) with normalized `qname`.
#[derive(Debug, Clone)]
pub struct FastqPair {
    pub id: String,
    pub r1: PackedRead2Bit,
    pub r2: PackedRead2Bit,
}

/// Arbitrary-length single-end / long-read FASTQ record (`ONT directRNA`, `directcDNA`, `PacBio Iso-Seq`).
#[derive(Debug, Clone)]
pub struct LongFastqRecord {
    pub id: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Read up to `max_reads` arbitrary-length single-end / long-read records from plain or `.gz` FASTQ files.
///
/// # Errors
/// Returns [`IoError`] on I/O failure or truncated 4-line FASTQ blocks.
pub fn read_long_fastq(
    path: &Path,
    max_reads: Option<usize>,
) -> Result<Vec<LongFastqRecord>, IoError> {
    let mut rdr = open_maybe_gzip(path)?;
    let cap = max_reads.unwrap_or(2_048).min(65_536);
    let mut out = Vec::with_capacity(cap);
    let mut bufs = FastqLineScratch::default();

    while max_reads.is_none_or(|limit| out.len() < limit) {
        if !read_raw_fastq_block(&mut *rdr, path, &mut bufs)? {
            break;
        }
        let hdr = trim_ascii_end(&bufs.hdr);
        let id = normalize_read_id(&hdr[1..]);
        let seq: Vec<u8> = trim_ascii_end(&bufs.seq)
            .iter()
            .map(|&b| match b {
                b'U' => b'T',
                b'u' => b't',
                other => other,
            })
            .collect();
        let qual = trim_ascii_end(&bufs.qual).to_vec();
        out.push(LongFastqRecord { id, seq, qual });
    }
    Ok(out)
}

/// Read up to `max_pairs` paired-end records from plain or `.gz` FASTQ files.
///
/// # Errors
/// Returns [`IoError`] on I/O failure or truncated 4-line FASTQ blocks.
pub fn read_fastq_pairs(
    r1_path: &Path,
    r2_path: &Path,
    max_pairs: Option<usize>,
) -> Result<Vec<FastqPair>, IoError> {
    let mut r1 = open_maybe_gzip(r1_path)?;
    let mut r2 = open_maybe_gzip(r2_path)?;
    let cap = max_pairs.unwrap_or(8_192).min(65_536);
    let mut out = Vec::with_capacity(cap);
    let mut bufs1 = FastqLineScratch::default();
    let mut bufs2 = FastqLineScratch::default();

    while max_pairs.is_none_or(|limit| out.len() < limit) {
        let rec1 = read_one_fastq(&mut *r1, r1_path, &mut bufs1)?;
        let rec2 = read_one_fastq(&mut *r2, r2_path, &mut bufs2)?;
        match (rec1, rec2) {
            (Some((id1, p1)), Some((_id2, p2))) => {
                out.push(FastqPair {
                    id: id1,
                    r1: p1,
                    r2: p2,
                });
            }
            (None, None) => break,
            _ => {
                return Err(IoError::Parse {
                    path: r1_path.to_path_buf(),
                    detail: "mismatched R1/R2 FASTQ record counts".to_owned(),
                });
            }
        }
    }
    Ok(out)
}

#[derive(Default)]
struct FastqLineScratch {
    hdr: Vec<u8>,
    seq: Vec<u8>,
    plus: Vec<u8>,
    qual: Vec<u8>,
}

fn read_one_fastq(
    reader: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
) -> Result<Option<(String, PackedRead2Bit)>, IoError> {
    if !read_raw_fastq_block(reader, path, s)? {
        return Ok(None);
    }
    let hdr = trim_ascii_end(&s.hdr);
    let id = normalize_read_id(&hdr[1..]);
    let seq = trim_ascii_end(&s.seq);
    let qual = trim_ascii_end(&s.qual);
    Ok(Some((id, PackedRead2Bit::from_ascii(seq, qual))))
}

fn read_raw_fastq_block(
    reader: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
) -> Result<bool, IoError> {
    s.hdr.clear();
    let n = reader
        .read_until(b'\n', &mut s.hdr)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
    if n == 0 {
        return Ok(false);
    }
    let hdr = trim_ascii_end(&s.hdr);
    if hdr.is_empty() {
        return Ok(false);
    }
    if hdr[0] != b'@' {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "expected '@' at FASTQ header".to_owned(),
        });
    }
    for buf in [&mut s.seq, &mut s.plus, &mut s.qual] {
        buf.clear();
        let read_n = reader
            .read_until(b'\n', buf)
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        if read_n == 0 {
            return Err(IoError::Parse {
                path: path.to_path_buf(),
                detail: "truncated 4-line FASTQ block".to_owned(),
            });
        }
    }
    Ok(true)
}

fn normalize_read_id(raw: &[u8]) -> String {
    let ws = raw
        .iter()
        .position(u8::is_ascii_whitespace)
        .unwrap_or(raw.len());
    let mut token = &raw[..ws];
    if token.len() > 2
        && token[token.len() - 2] == b'/'
        && (token[token.len() - 1] == b'1' || token[token.len() - 1] == b'2')
    {
        token = &token[..token.len() - 2];
    }
    String::from_utf8_lossy(token).into_owned()
}
