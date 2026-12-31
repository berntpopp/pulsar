//! Paired-end plain and `.fastq.gz` reader packing directly into [`PackedRead2Bit`].

use std::hash::{Hash, Hasher};
use std::io::BufRead;
use std::path::Path;

use pulsar_core::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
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
    /// Uppercase `ACGTN` `(R1, R2)` sequences, set only when a mate exceeds [`MAX_PACKED_READ_LEN`].
    /// Over-length mates then carry an empty (`len == 0`) `r1`/`r2`; aligners and writers must read these instead.
    pub long_seqs: Option<Box<(Vec<u8>, Vec<u8>)>>,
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
    while max_reads.is_none_or(|limit| out.len() < limit)
        && let Some(r) = next_long_record(&mut *rdr, path, &mut bufs)?
    {
        out.push(r);
    }
    Ok(out)
}

/// All records of [`read_long_fastq`] in input order, `chunk` at a time, parsed on a reader
/// thread while `on_chunk` handles the previous chunk.
///
/// # Errors
/// The first [`IoError`] of the file (after the chunks before it), or the first error of `on_chunk`.
pub fn stream_long_fastq<E: From<IoError>>(
    path: &Path,
    chunk: usize,
    mut on_chunk: impl FnMut(Vec<LongFastqRecord>) -> Result<(), E>,
) -> Result<(), E> {
    let (tx, rx) = std::sync::mpsc::sync_channel(1);
    std::thread::scope(|s| {
        spawn_in(s, path, move || {
            if let Err(e) = send_long_chunks(path, chunk.max(1), &tx) {
                let _ = tx.send(Err(e));
            }
        })?;
        for batch in rx {
            on_chunk(batch?)?;
        }
        Ok(())
    })
}

type LongChunkTx = std::sync::mpsc::SyncSender<Result<Vec<LongFastqRecord>, IoError>>;

/// Parse `path` into `chunk`-record batches for [`stream_long_fastq`]; stops early if it hung up.
fn send_long_chunks(path: &Path, chunk: usize, tx: &LongChunkTx) -> Result<(), IoError> {
    let (mut rdr, mut bufs) = (open_maybe_gzip(path)?, FastqLineScratch::default());
    let mut batch = Vec::with_capacity(chunk);
    while let Some(r) = next_long_record(&mut *rdr, path, &mut bufs)? {
        batch.push(r);
        if batch.len() >= chunk {
            let full = std::mem::replace(&mut batch, Vec::with_capacity(chunk));
            if tx.send(Ok(full)).is_err() {
                return Ok(());
            }
        }
    }
    let _ = tx.send(Ok(batch));
    Ok(())
}

fn next_long_record(
    rdr: &mut dyn BufRead,
    path: &Path,
    bufs: &mut FastqLineScratch,
) -> Result<Option<LongFastqRecord>, IoError> {
    if !read_raw_fastq_block(rdr, path, bufs)? {
        return Ok(None);
    }
    let hdr = trim_ascii_end(&bufs.hdr);
    let id = cut_read_name(normalize_read_id(&hdr[1..]));
    let seq: Vec<u8> = trim_ascii_end(&bufs.seq)
        .iter()
        .map(|&b| match b {
            b'U' => b'T',
            b'u' => b't',
            other => other,
        })
        .collect();
    let qual = trim_ascii_end(&bufs.qual).to_vec();
    Ok(Some(LongFastqRecord { id, seq, qual }))
}

type R1Batch = Vec<ParsedMate>;

/// Stream paired-end FASTQ records from `(r1_path, r2_path)` in chunks of at most `chunk_size` pairs.
/// `on_chunk` may take the pairs out of the vector (e.g. `Vec::append`); it is cleared afterwards.
///
/// # Errors
/// Returns `E` if reading or parsing either FASTQ fails, if mate counts or IDs mismatch, or if `on_chunk` fails.
pub fn for_each_paired_fastq_chunk_with_ids<E, F>(
    r1_path: &Path,
    r2_path: &Path,
    chunk_size: usize,
    on_chunk: F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&mut Vec<FastqPair>) -> Result<(), E>,
{
    stream_paired_fastq(r1_path, r2_path, chunk_size, None, on_chunk)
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
    let mut out = Vec::with_capacity(max_pairs.unwrap_or(8_192).min(65_536));
    stream_paired_fastq(r1_path, r2_path, FASTQ_PAIR_CHUNK, max_pairs, |chunk| {
        if chunk.iter().any(|p| p.long_seqs.is_some()) {
            return Err(fq_err(r1_path, READ_TOO_LONG_HINT));
        }
        out.append(chunk);
        Ok(())
    })?;
    Ok(out)
}

/// Stream single-end short-read FASTQ records from `path` in chunks of at most `chunk_size` records
/// wrapped as [`FastqPair`] with [`PackedRead2Bit::unpaired_empty`] `r2`; `on_chunk` may take them.
///
/// # Errors
/// Returns `E` if reading or parsing the FASTQ fails, or if `on_chunk` fails.
pub fn for_each_single_fastq_chunk_with_ids<E, F>(
    path: &Path,
    chunk_size: usize,
    mut on_chunk: F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&mut Vec<FastqPair>) -> Result<(), E>,
{
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<R1Batch, IoError>>(2);
    let batch_cap = chunk_size.clamp(1, FASTQ_PAIR_CHUNK);
    std::thread::scope(|s| {
        spawn_in(s, path, move || {
            produce_r1_batches(path, batch_cap, None, &tx);
        })?;
        let empty_r2 = PackedRead2Bit::unpaired_empty();
        let mut chunk = Vec::with_capacity(batch_cap);
        // By value: `rx` must drop when this closure returns early, or the scope joins a producer
        // still blocked in `send`.
        for res in rx {
            let batch = res?;
            if batch.is_empty() {
                break;
            }
            chunk.clear();
            chunk.extend(batch.into_iter().map(|(id, r1, q1, raw1)| FastqPair {
                id: cut_read_name(id),
                r1,
                r2: empty_r2,
                q1,
                q2: Vec::new(),
                long_seqs: raw1.map(|s| Box::new((s, Vec::new()))),
            }));
            on_chunk(&mut chunk)?;
        }
        Ok(())
    })
}

fn produce_r1_batches(
    r1_path: &Path,
    batch_cap: usize,
    max_pairs: Option<usize>,
    tx: &std::sync::mpsc::SyncSender<Result<R1Batch, IoError>>,
) {
    let mut rdr1 = match open_maybe_gzip(r1_path) {
        Ok(r) => r,
        Err(e) => {
            let _ = tx.send(Err(e));
            return;
        }
    };
    let (mut s1, mut seen) = (FastqLineScratch::default(), 0usize);
    loop {
        let rem = max_pairs.map_or(batch_cap, |lim| (lim - seen).min(batch_cap));
        if rem == 0 {
            break;
        }
        match read_r1_batch(&mut *rdr1, r1_path, &mut s1, rem) {
            Ok(batch) => {
                let empty = batch.is_empty();
                seen += batch.len();
                if tx.send(Ok(batch)).is_err() || empty {
                    break;
                }
            }
            Err(e) => {
                let _ = tx.send(Err(e));
                break;
            }
        }
    }
}

fn stream_paired_fastq<E, F>(
    r1_path: &Path,
    r2_path: &Path,
    chunk_size: usize,
    max_pairs: Option<usize>,
    mut on_chunk: F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&mut Vec<FastqPair>) -> Result<(), E>,
{
    let (tx1, rx1) = std::sync::mpsc::sync_channel::<Result<R1Batch, IoError>>(2);
    let (tx2, rx2) = std::sync::mpsc::sync_channel::<Result<R1Batch, IoError>>(2);
    let (tx_c, rx_c) = std::sync::mpsc::sync_channel::<Result<Vec<FastqPair>, IoError>>(1);
    let (tx_back, rx_back) = std::sync::mpsc::sync_channel::<Vec<FastqPair>>(2);
    let batch_cap = chunk_size.clamp(1, FASTQ_PAIR_CHUNK);
    std::thread::scope(|s| {
        // R1 and R2 are inflated and parsed on their own threads, and paired into chunks on a
        // third, so reading (and freeing used chunks) overlaps alignment.
        spawn_in(s, r1_path, move || {
            produce_r1_batches(r1_path, batch_cap, max_pairs, &tx1);
        })?;
        spawn_in(s, r2_path, move || {
            produce_r1_batches(r2_path, batch_cap, max_pairs, &tx2);
        })?;
        spawn_in(s, r1_path, move || {
            let mut send = |c: &mut Vec<FastqPair>| -> Result<(), IoError> {
                let mut full = rx_back
                    .try_recv()
                    .unwrap_or_else(|_| Vec::with_capacity(batch_cap));
                full.clear(); // drops the pairs of a used chunk here
                std::mem::swap(c, &mut full);
                tx_c.send(Ok(full))
                    .map_err(|_| fq_err(r1_path, "FASTQ consumer stopped"))
            };
            if let Err(e) = pair_mate_batches(r1_path, chunk_size.max(1), (rx1, rx2), &mut send) {
                let _ = tx_c.send(Err(e)); // nobody listens if the consumer stopped first
            }
        })?;
        consume_chunks(rx_c, &tx_back, &mut on_chunk)
    })
}

/// Hand each paired chunk to `on_chunk` in order and return its buffer to the pairing thread.
fn consume_chunks<E, F>(
    rx: std::sync::mpsc::Receiver<Result<Vec<FastqPair>, IoError>>,
    back: &std::sync::mpsc::SyncSender<Vec<FastqPair>>,
    on_chunk: &mut F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&mut Vec<FastqPair>) -> Result<(), E>,
{
    for res in rx {
        let mut chunk = res?;
        on_chunk(&mut chunk)?;
        let _ = back.try_send(chunk); // full or closed: drop it here instead
    }
    Ok(())
}

fn read_r1_batch(
    rdr: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
    limit: usize,
) -> Result<R1Batch, IoError> {
    let mut out = Vec::with_capacity(limit.min(4_096));
    while out.len() < limit {
        let Some((r1, raw1)) = read_one_fastq_mate(rdr, path, s)? else {
            break;
        };
        let id = normalize_read_id(&trim_ascii_end(&s.hdr)[1..]);
        let q = mate_qual(s, r1, raw1.as_deref());
        out.push((id, r1, q, raw1));
    }
    Ok(out)
}

type BatchRx = std::sync::mpsc::Receiver<Result<R1Batch, IoError>>;

fn pair_mate_batches<E, F>(
    r1_path: &Path,
    cap: usize,
    (rx1, rx2): (BatchRx, BatchRx),
    on_chunk: &mut F,
) -> Result<(), E>
where
    E: From<IoError>,
    F: FnMut(&mut Vec<FastqPair>) -> Result<(), E>,
{
    let mut chunk = Vec::with_capacity(cap.min(FASTQ_PAIR_CHUNK));
    loop {
        // A closed channel means the producer stopped at `max_pairs`, same as an empty batch.
        let b1 = rx1.recv().unwrap_or_else(|_| Ok(Vec::new()))?;
        let b2 = rx2.recv().unwrap_or_else(|_| Ok(Vec::new()))?;
        if b1.len() != b2.len() {
            return Err(fq_err(r1_path, "mismatched R1/R2 FASTQ record counts").into());
        }
        if b1.is_empty() {
            break;
        }
        for (m1, m2) in b1.into_iter().zip(b2) {
            chunk.push(pair_mates(r1_path, m1, m2)?);
            if chunk.len() >= cap {
                on_chunk(&mut chunk)?;
                chunk.clear();
            }
        }
    }
    if !chunk.is_empty() {
        on_chunk(&mut chunk)?;
    }
    Ok(())
}

type ParsedMate = (String, PackedRead2Bit, Vec<u8>, Option<Vec<u8>>);

fn pair_mates(
    r1_path: &Path,
    (id1, r1, q1, raw1): ParsedMate,
    (id2, r2, q2, raw2): ParsedMate,
) -> Result<FastqPair, IoError> {
    if id1 != id2 {
        return Err(fq_err(r1_path, "mismatched R1/R2 FASTQ mate IDs"));
    }
    let long_seqs = (raw1.is_some() || raw2.is_some()).then(|| {
        let s1 = raw1.unwrap_or_else(|| r1.to_ascii());
        Box::new((s1, raw2.unwrap_or_else(|| r2.to_ascii())))
    });
    Ok(FastqPair {
        id: cut_read_name(id1),
        r1,
        r2,
        q1,
        q2,
        long_seqs,
    })
}

const FASTQ_PAIR_CHUNK: usize = 16_384;
type MateChunk = Vec<(u64, PackedRead2Bit)>;

/// Read up to `max_pairs` paired-end 2-bit records from plain or `.gz` FASTQ files without header `String` allocations.
///
/// # Errors
/// Returns [`IoError`] on I/O failure or truncated 4-line FASTQ blocks.
pub fn read_fastq_pairs_2bit(
    r1_path: &Path,
    r2_path: &Path,
    max_pairs: Option<usize>,
) -> Result<Vec<(PackedRead2Bit, PackedRead2Bit)>, IoError> {
    let (tx_c1, rx_c1) = std::sync::mpsc::sync_channel::<MateChunk>(1);
    let (tx_buf, rx_buf) = std::sync::mpsc::sync_channel::<MateChunk>(1);
    let _ = tx_buf.send(Vec::with_capacity(FASTQ_PAIR_CHUNK));
    std::thread::scope(|s| {
        let r1_worker = spawn_in(s, r1_path, move || -> Result<(), IoError> {
            let mut rdr1 = open_maybe_gzip(r1_path)?;
            let mut s1 = FastqLineScratch::default();
            let mut seen = 0usize;
            while let Ok(mut c1) = rx_buf.recv() {
                let rem =
                    max_pairs.map_or(FASTQ_PAIR_CHUNK, |lim| (lim - seen).min(FASTQ_PAIR_CHUNK));
                read_fastq_mate_chunk(&mut *rdr1, r1_path, &mut s1, rem, &mut c1)?;
                seen += c1.len();
                let done = c1.is_empty() || seen >= max_pairs.unwrap_or(usize::MAX);
                if tx_c1.send(c1).is_err() || done {
                    break;
                }
            }
            Ok(())
        })?;
        let r2_res = collect_paired_2bit_chunks((r1_path, r2_path), max_pairs, &rx_c1, &tx_buf);
        drop((rx_c1, tx_buf));
        r1_worker.join().map_err(|_| IoError::Parse {
            path: r1_path.to_path_buf(),
            detail: "FASTQ R1 worker thread panicked".to_owned(),
        })??;
        r2_res
    })
}

fn collect_paired_2bit_chunks(
    (r1_path, r2_path): (&Path, &Path),
    max_pairs: Option<usize>,
    rx_c1: &std::sync::mpsc::Receiver<MateChunk>,
    tx_buf: &std::sync::mpsc::SyncSender<MateChunk>,
) -> Result<Vec<(PackedRead2Bit, PackedRead2Bit)>, IoError> {
    let mut rdr2 = open_maybe_gzip(r2_path)?;
    let mut s2 = FastqLineScratch::default();
    let mut c2 = Vec::with_capacity(FASTQ_PAIR_CHUNK);
    let mut out = Vec::with_capacity(max_pairs.unwrap_or(8_192).min(65_536));
    loop {
        let rem = max_pairs.map_or(FASTQ_PAIR_CHUNK, |lim| {
            (lim - out.len()).min(FASTQ_PAIR_CHUNK)
        });
        if rem == 0 {
            break;
        }
        read_fastq_mate_chunk(&mut *rdr2, r2_path, &mut s2, rem, &mut c2)?;
        let Ok(c1) = rx_c1.recv() else { break };
        if c1.len() != c2.len() {
            return Err(IoError::Parse {
                path: r1_path.to_path_buf(),
                detail: "mismatched R1/R2 FASTQ record counts".to_owned(),
            });
        }
        if c1.is_empty() {
            break;
        }
        for (&(h1, r1), &(h2, r2)) in c1.iter().zip(&c2) {
            if h1 != h2 {
                return Err(IoError::Parse {
                    path: r1_path.to_path_buf(),
                    detail: "mismatched R1/R2 FASTQ mate IDs".to_owned(),
                });
            }
            out.push((r1, r2));
        }
        let _ = tx_buf.send(c1);
    }
    Ok(out)
}

fn read_fastq_mate_chunk(
    rdr: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
    limit: usize,
    out: &mut Vec<(u64, PackedRead2Bit)>,
) -> Result<(), IoError> {
    out.clear();
    while out.len() < limit {
        let Some(packed) = read_one_fastq_packed(rdr, path, s)? else {
            break;
        };
        let mut hasher = FxHasher::default();
        normalize_read_id_slice(&trim_ascii_end(&s.hdr)[1..]).hash(&mut hasher);
        out.push((hasher.finish(), packed));
    }
    Ok(())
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
            detail: format!("{e}: {READ_TOO_LONG_HINT}"),
        })
}

const READ_TOO_LONG_HINT: &str = "reads > 192 bp (packed short-read limit) are only supported by \
`pulsar align --pair/--fq1/--fq2/--single`, which tiles them; use `--long` for long reads";

/// A packed mate, plus its uppercase ASCII bases when it exceeds [`MAX_PACKED_READ_LEN`].
type PackedOrRawMate = (PackedRead2Bit, Option<Vec<u8>>);

/// Read one FASTQ record: mates `<= MAX_PACKED_READ_LEN` are packed, longer mates are
/// returned as uppercase `ACGTN` ASCII next to an empty (`len == 0`) packed read.
fn read_one_fastq_mate(
    reader: &mut dyn BufRead,
    path: &Path,
    s: &mut FastqLineScratch,
) -> Result<Option<PackedOrRawMate>, IoError> {
    if !read_raw_fastq_block(reader, path, s)? {
        return Ok(None);
    }
    let seq = trim_ascii_end(&s.seq);
    if seq.len() <= MAX_PACKED_READ_LEN {
        let packed = PackedRead2Bit::from_ascii(seq, trim_ascii_end(&s.qual));
        return Ok(Some((packed, None)));
    }
    let raw = seq
        .iter()
        .map(|&b| match b | 0x20 {
            b'a' => b'A',
            b'c' => b'C',
            b'g' => b'G',
            b't' | b'u' => b'T',
            _ => b'N',
        })
        .collect();
    Ok(Some((PackedRead2Bit::from_ascii(&[], &[]), Some(raw))))
}

fn mate_qual(s: &FastqLineScratch, read: PackedRead2Bit, raw: Option<&[u8]>) -> Vec<u8> {
    let q = trim_ascii_end(&s.qual);
    let n = raw.map_or(usize::from(read.len), <[u8]>::len);
    q[..n.min(q.len())].to_vec()
}

/// `s.spawn(f)`, but an OS refusal to start a thread is an error naming `path`, not a panic.
fn spawn_in<'s, T: Send + 's>(
    s: &'s std::thread::Scope<'s, '_>,
    path: &Path,
    f: impl FnOnce() -> T + Send + 's,
) -> Result<std::thread::ScopedJoinHandle<'s, T>, IoError> {
    std::thread::Builder::new()
        .spawn_scoped(s, f)
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })
}

fn fq_err(path: &Path, detail: &str) -> IoError {
    IoError::Parse {
        path: path.to_path_buf(),
        detail: detail.to_owned(),
    }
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
        return Err(fq_err(path, "expected '@' at FASTQ header"));
    }
    if normalize_read_id_slice(&hdr[1..]).is_empty() {
        return Err(fq_err(path, "FASTQ record has empty read ID after '@'"));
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
            return Err(fq_err(path, "truncated 4-line FASTQ block"));
        }
    }
    if !trim_ascii_end(&s.plus).starts_with(b"+") {
        return Err(fq_err(path, "expected '+' separator line in FASTQ block"));
    }
    let qual = trim_ascii_end(&s.qual);
    if trim_ascii_end(&s.seq).len() != qual.len() {
        return Err(fq_err(
            path,
            "mismatched FASTQ sequence and quality lengths",
        ));
    }
    if qual.iter().any(|&q| !matches!(q, b'!'..=b'~')) {
        return Err(fq_err(
            path,
            "FASTQ quality byte outside Phred+33 ASCII range (33..=126)",
        ));
    }
    Ok(true)
}

/// Longest `QNAME` of SAM and BAM (`SAMv1` 1.4); `samtools` cannot read a SAM file with a longer one.
const MAX_QNAME_LEN: usize = 254;

/// Cut a read name to [`MAX_QNAME_LEN`] bytes, after the mate names were compared in full.
fn cut_read_name(mut id: String) -> String {
    id.truncate(id.floor_char_boundary(MAX_QNAME_LEN));
    id
}

/// The read name: up to the first blank, without `/1` or `/2`.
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
