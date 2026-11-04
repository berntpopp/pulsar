//! Paired-end plain and `.fastq.gz` reader packing directly into [`PackedRead2Bit`].

use std::hash::{Hash, Hasher};
use std::io::BufRead;
use std::path::Path;

use pulsar_core::seq::PackedRead2Bit;
use rustc_hash::FxHasher;

use crate::error::{IoError, open_maybe_gzip};
use crate::fasta::trim_ascii_end;

/// Single packed paired-end fragment (`R1`, `R2`) with normalized `qname` and Phred+33 quality bytes.
#[derive(Debug, Clone)]
pub struct FastqPair {
    pub id: String,
    pub r1: PackedRead2Bit,
    pub r2: PackedRead2Bit,
    pub q1: Vec<u8>,
    pub q2: Vec<u8>,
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

/// Stream paired-end FASTQ records from `(r1_path, r2_path)` in chunks of at most `chunk_size` pairs.
///
/// # Errors
/// Returns `E` if reading or parsing either FASTQ fails, if mate counts or IDs mismatch, or if `on_chunk` fails.
pub fn for_each_paired_fastq_chunk_with_ids<E, F>(
    r1_path: &Path,
    r2_path: &Path,
    chunk_size: usize,
    mut on_chunk: F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&[FastqPair]) -> Result<(), E>,
{
    let (mut rdr1, mut rdr2) = (open_maybe_gzip(r1_path)?, open_maybe_gzip(r2_path)?);
    let cap = chunk_size.max(1);
    let mut chunk = Vec::with_capacity(cap);
    let (mut s1, mut s2) = (FastqLineScratch::default(), FastqLineScratch::default());
    while let Some(pair) = read_one_fastq_pair(
        &mut *rdr1,
        &mut *rdr2,
        (r1_path, r2_path),
        (&mut s1, &mut s2),
    )? {
        chunk.push(pair);
        if chunk.len() >= cap {
            on_chunk(&chunk)?;
            chunk.clear();
        }
    }
    if !chunk.is_empty() {
        on_chunk(&chunk)?;
    }
    Ok(())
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
    let (mut rdr1, mut rdr2) = (open_maybe_gzip(r1_path)?, open_maybe_gzip(r2_path)?);
    let mut out = Vec::with_capacity(max_pairs.unwrap_or(8_192).min(65_536));
    let (mut s1, mut s2) = (FastqLineScratch::default(), FastqLineScratch::default());
    while max_pairs.is_none_or(|limit| out.len() < limit) {
        let Some(pair) = read_one_fastq_pair(
            &mut *rdr1,
            &mut *rdr2,
            (r1_path, r2_path),
            (&mut s1, &mut s2),
        )?
        else {
            break;
        };
        out.push(pair);
    }
    Ok(out)
}

fn read_one_fastq_pair(
    rdr1: &mut dyn BufRead,
    rdr2: &mut dyn BufRead,
    (r1_path, r2_path): (&Path, &Path),
    (s1, s2): (&mut FastqLineScratch, &mut FastqLineScratch),
) -> Result<Option<FastqPair>, IoError> {
    let p1 = read_one_fastq_packed(rdr1, r1_path, s1)?;
    let p2 = read_one_fastq_packed(rdr2, r2_path, s2)?;
    let (Some(r1), Some(r2)) = (p1, p2) else {
        if p1.is_some() != p2.is_some() {
            return Err(IoError::Parse {
                path: r1_path.to_path_buf(),
                detail: "mismatched R1/R2 FASTQ record counts".to_owned(),
            });
        }
        return Ok(None);
    };
    let (hdr1, hdr2) = (trim_ascii_end(&s1.hdr), trim_ascii_end(&s2.hdr));
    let (id1, id2) = (
        normalize_read_id_slice(&hdr1[1..]),
        normalize_read_id_slice(&hdr2[1..]),
    );
    if id1 != id2 {
        return Err(IoError::Parse {
            path: r1_path.to_path_buf(),
            detail: "mismatched R1/R2 FASTQ mate IDs".to_owned(),
        });
    }
    let (q1, q2) = (trim_ascii_end(&s1.qual), trim_ascii_end(&s2.qual));
    Ok(Some(FastqPair {
        id: String::from_utf8_lossy(id1).into_owned(),
        r1,
        r2,
        q1: q1[..usize::from(r1.len).min(q1.len())].to_vec(),
        q2: q2[..usize::from(r2.len).min(q2.len())].to_vec(),
    }))
}

/// Read up to `max_pairs` paired-end 2-bit records from plain or `.gz` FASTQ files without header `String` allocations.
///
/// # Errors
/// Returns [`IoError`] on I/O failure or truncated 4-line FASTQ blocks.
pub fn read_fastq_pairs_2bit(
    r1_path: &Path,
    r2_path: &Path,
    max_pairs: Option<usize>,
) -> Result<Vec<(PackedRead2Bit, PackedRead2Bit)>, IoError> {
    let mut res1 = Ok(Vec::new());
    let mut res2 = Ok(Vec::new());
    std::thread::scope(|s| {
        s.spawn(|| {
            res1 = read_fastq_mate_packed(r1_path, max_pairs);
        });
        res2 = read_fastq_mate_packed(r2_path, max_pairs);
    });
    let r1_recs = res1?;
    let r2_recs = res2?;
    if r1_recs.len() != r2_recs.len() {
        return Err(IoError::Parse {
            path: r1_path.to_path_buf(),
            detail: "mismatched R1/R2 FASTQ record counts".to_owned(),
        });
    }
    r1_recs
        .into_iter()
        .zip(r2_recs)
        .map(|((h1, r1), (h2, r2))| {
            if h1 != h2 {
                return Err(IoError::Parse {
                    path: r1_path.to_path_buf(),
                    detail: "mismatched R1/R2 FASTQ mate IDs".to_owned(),
                });
            }
            Ok((r1, r2))
        })
        .collect()
}

fn read_fastq_mate_packed(
    path: &Path,
    max_pairs: Option<usize>,
) -> Result<Vec<(u64, PackedRead2Bit)>, IoError> {
    read_fastq_mate_records(path, max_pairs, |b, packed| {
        let mut hasher = FxHasher::default();
        normalize_read_id_slice(&trim_ascii_end(&b.hdr)[1..]).hash(&mut hasher);
        (hasher.finish(), packed)
    })
}

fn read_fastq_mate_records<T>(
    path: &Path,
    max_pairs: Option<usize>,
    mut map_rec: impl FnMut(&FastqLineScratch, PackedRead2Bit) -> T,
) -> Result<Vec<T>, IoError> {
    let mut rdr = open_maybe_gzip(path)?;
    let cap = max_pairs.unwrap_or(8_192).min(65_536);
    let mut out = Vec::with_capacity(cap);
    let mut bufs = FastqLineScratch::default();
    while max_pairs.is_none_or(|limit| out.len() < limit) {
        let Some(packed) = read_one_fastq_packed(&mut *rdr, path, &mut bufs)? else {
            break;
        };
        out.push(map_rec(&bufs, packed));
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

fn read_one_fastq_packed(
    reader: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
) -> Result<Option<PackedRead2Bit>, IoError> {
    if !read_raw_fastq_block(reader, path, s)? {
        return Ok(None);
    }
    let seq = trim_ascii_end(&s.seq);
    let qual = trim_ascii_end(&s.qual);
    PackedRead2Bit::try_from_ascii_with_qual(seq, qual)
        .map(Some)
        .map_err(|e| IoError::Parse {
            path: path.to_path_buf(),
            detail: e.to_string(),
        })
}

fn read_raw_fastq_block(
    reader: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
) -> Result<bool, IoError> {
    loop {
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
        if !trim_ascii_end(&s.hdr).is_empty() {
            break;
        }
    }
    let hdr = trim_ascii_end(&s.hdr);
    if hdr[0] != b'@' {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "expected '@' at FASTQ header".to_owned(),
        });
    }
    if normalize_read_id_slice(&hdr[1..]).is_empty() {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "FASTQ record has empty read ID after '@'".to_owned(),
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
    if !trim_ascii_end(&s.plus).starts_with(b"+") {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "expected '+' separator line in FASTQ block".to_owned(),
        });
    }
    if trim_ascii_end(&s.seq).len() != trim_ascii_end(&s.qual).len() {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "mismatched FASTQ sequence and quality lengths".to_owned(),
        });
    }
    Ok(true)
}

fn normalize_read_id_slice(raw: &[u8]) -> &[u8] {
    let ws = raw
        .iter()
        .position(u8::is_ascii_whitespace)
        .unwrap_or(raw.len());
    let token = &raw[..ws];
    if token.len() >= 2
        && token[token.len() - 2] == b'/'
        && (token[token.len() - 1] == b'1' || token[token.len() - 1] == b'2')
    {
        &token[..token.len() - 2]
    } else {
        token
    }
}

fn normalize_read_id(raw: &[u8]) -> String {
    String::from_utf8_lossy(normalize_read_id_slice(raw)).into_owned()
}
