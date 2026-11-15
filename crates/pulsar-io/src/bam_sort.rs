//! Bounded-memory coordinate-sorted BAM writer (external merge sort).
//!
//! Pairs are buffered up to `spill_pairs`; each full buffer is coordinate-sorted, encoded and
//! written as a sorted run (one fast gzip member per 4,096 records) to `<out>.pulsar-sort.<pid>/`.
//! `finish` k-way merges the runs into the BAM. Records sort by `(chrom, start, global pair index,
//! is_r2)`, the same key the in-memory writer uses, and are packed into BGZF blocks by the same
//! rule, so the BAM is byte-identical to one written from a single in-memory batch. The BAM is
//! written to `<out>.partial` and renamed to `<out>` by `finish`; the partial file and the runs are
//! removed on error or drop.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use flate2::Compression;
use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;

use pulsar_core::index::rayon::prelude::*;

use crate::bam_min::{
    BgzfPacker, MatePair, StreamingBamWriter, chunk_records, encode_bam_record, record_position,
};
use crate::error::IoError;
use crate::fasta::ContigView;
use crate::fastq::FastqPair;
use crate::ga4gh::extract_rg_id;

/// `(chrom, start, global pair index, is_r2)`: the in-memory writer's sort key, made global.
type RunKey = (u8, u32, u64, bool);
type RunReader = BufReader<MultiGzDecoder<BufReader<File>>>;

/// Pairs buffered in RAM before a sorted run is spilled to disk (~1.1 GB for 2x150 PE).
pub const DEFAULT_SPILL_PAIRS: usize = 1_000_000;
/// Records per BGZF packing group and groups compressed in parallel, as in `write_bam_records_chunk`.
const GROUP: usize = 4_096;
const GROUPS_PER_WRITE: usize = 32;

/// Coordinate-sorted BAM writer whose memory is bounded by `spill_pairs`, not by input size.
#[derive(Debug)]
pub struct SortingBamWriter {
    out: StreamingBamWriter<BufWriter<File>>,
    rg_id: Option<String>,
    spill_pairs: usize,
    pairs: Vec<FastqPair>,
    mates: Vec<MatePair>,
    spill: SpillDir,
    partial: Option<PartialBam>,
}

/// The BAM being written to `partial`; removed on drop unless `finish` renamed it to `target`.
#[derive(Debug)]
struct PartialBam {
    partial: PathBuf,
    target: PathBuf,
}

impl Drop for PartialBam {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.partial); // best effort; NotFound after the rename
    }
}

/// Sorted runs on disk; the directory is removed when this is dropped (finish, error or panic).
#[derive(Debug)]
struct SpillDir {
    dir: PathBuf,
    runs: Vec<PathBuf>,
    next_index: u64,
}

impl Drop for SpillDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir); // best effort; NotFound when nothing spilled
    }
}

impl SortingBamWriter {
    /// Create `<path>.partial` (or `path` itself for `/dev/stdout`, a pipe, ...) and write the
    /// `SO:coordinate` BAM header.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_pairs: usize,
    ) -> Result<Self, IoError> {
        let partial = (!is_special_file(path)).then(|| PartialBam {
            partial: partial_path(path),
            target: path.to_path_buf(),
        });
        let write_to = partial.as_ref().map_or(path, |p| p.partial.as_path());
        let out = StreamingBamWriter::create(write_to, contigs, Some(rg_and_cl))?;
        Ok(Self {
            out,
            rg_id: rg_and_cl.0.and_then(extract_rg_id),
            spill_pairs: spill_pairs.max(1),
            pairs: Vec::new(),
            mates: Vec::new(),
            spill: SpillDir {
                dir: spill_dir_for(path),
                runs: Vec::new(),
                next_index: 0,
            },
            partial,
        })
    }

    /// Move `pairs` (and copy their `mates`) into the buffer, spilling a sorted run when full.
    pub fn push(&mut self, pairs: &mut Vec<FastqPair>, mates: &[MatePair]) -> io::Result<()> {
        if pairs.len() != mates.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BAM batch: pairs and mates differ in length",
            ));
        }
        self.pairs.append(pairs);
        self.mates.extend_from_slice(mates);
        if self.pairs.len() >= self.spill_pairs {
            self.spill_run()?;
        }
        Ok(())
    }

    /// Write every record in coordinate order plus the `BGZF` EOF block.
    pub fn finish(mut self) -> io::Result<()> {
        if self.spill.runs.is_empty() {
            self.out.write_chunk(&self.pairs, &self.mates)?;
        } else {
            self.spill_run()?;
            (self.pairs, self.mates) = (Vec::new(), Vec::new()); // free the buffer before the merge
            merge_runs(&self.spill.runs, &mut self.out)?;
        }
        let Self {
            out,
            spill,
            partial,
            ..
        } = self;
        drop(out.finish()?); // flushed and closed before the rename
        drop(spill);
        if let Some(p) = partial {
            std::fs::rename(&p.partial, &p.target).map_err(|e| with_path(&p.partial, &e))?;
        }
        Ok(())
    }

    /// Sort the buffer, write it as run `k` (`[key][len][BAM record]` per record) and clear it.
    fn spill_run(&mut self) -> io::Result<()> {
        if self.pairs.is_empty() {
            return Ok(());
        }
        let path = self
            .spill
            .dir
            .join(format!("run_{}", self.spill.runs.len()));
        self.write_run(&path).map_err(|e| with_path(&path, &e))?;
        // Listed only once complete: a failed spill keeps its pairs buffered, so a retry cannot duplicate them.
        self.spill.runs.push(path);
        self.spill.next_index += u64::try_from(self.pairs.len()).map_err(io::Error::other)?;
        self.pairs.clear();
        self.mates.clear();
        Ok(())
    }

    fn write_run(&self, path: &Path) -> io::Result<()> {
        std::fs::create_dir_all(&self.spill.dir)?;
        let mut w = BufWriter::with_capacity(4 << 20, File::create(path)?);
        let data = (self.pairs.as_slice(), self.mates.as_slice());
        let (base, rg) = (self.spill.next_index, self.rg_id.as_deref());
        for sup in chunk_records(data.0, data.1).chunks(GROUP * GROUPS_PER_WRITE) {
            for bytes in sup
                .par_chunks(GROUP)
                .map(|c| encode_run_group(c, data, base, rg))
                .collect::<io::Result<Vec<_>>>()?
            {
                w.write_all(&bytes)?;
            }
        }
        w.flush()
    }
}

/// Encode one group of records as `[key][len][BAM record]`s in a fast gzip member (the runs
/// are ~3x smaller than raw; a run file is a concatenation of these members).
fn encode_run_group(
    recs: &[(usize, bool)],
    data: (&[FastqPair], &[MatePair]),
    base: u64,
    rg_id: Option<&str>,
) -> io::Result<Vec<u8>> {
    let (mut out, mut rec) = (Vec::new(), Vec::new());
    for &(i, is_r2) in recs {
        rec.clear();
        encode_bam_record(&mut rec, data, (i, is_r2), rg_id);
        let (chrom, pos) = record_position(data.1, i, is_r2);
        let index = base + u64::try_from(i).map_err(io::Error::other)?;
        out.push(chrom);
        out.extend_from_slice(&pos.to_le_bytes());
        out.extend_from_slice(&index.to_le_bytes());
        out.push(u8::from(is_r2));
        out.extend_from_slice(
            &u32::try_from(rec.len())
                .map_err(io::Error::other)?
                .to_le_bytes(),
        );
        out.extend_from_slice(&rec);
    }
    let mut gz = GzEncoder::new(Vec::with_capacity(out.len() >> 1), Compression::fast());
    gz.write_all(&out)?;
    gz.finish()
}

/// Read the next `[key][len][record]` of a run into `rec`; `None` at a clean end of file.
fn next_record(r: &mut impl BufRead, rec: &mut Vec<u8>) -> io::Result<Option<RunKey>> {
    if r.fill_buf()?.is_empty() {
        return Ok(None);
    }
    let mut h = [0u8; 18];
    r.read_exact(&mut h)?;
    let u32_at = |o: usize| u32::from_le_bytes([h[o], h[o + 1], h[o + 2], h[o + 3]]);
    let mut index = [0u8; 8];
    index.copy_from_slice(&h[5..13]);
    rec.resize(usize::try_from(u32_at(14)).map_err(io::Error::other)?, 0);
    r.read_exact(rec)?;
    Ok(Some((
        h[0],
        u32_at(1),
        u64::from_le_bytes(index),
        h[13] != 0,
    )))
}

/// Records of one packing group, concatenated, with each record's end offset.
#[derive(Default)]
struct Group {
    bytes: Vec<u8>,
    ends: Vec<usize>,
}

/// Up to [`RUN_BATCH`] records of one run, decoded on that run's thread; empty at end of run.
#[derive(Default)]
struct RunBatch {
    keys: Vec<RunKey>,
    recs: Group,
}
const RUN_BATCH: usize = 1_024;
type BatchRx = Receiver<io::Result<RunBatch>>;

/// Inflate and parse run `path` into [`RunBatch`]es; the last one sent is empty (clean end).
fn decode_run(path: &Path, tx: &SyncSender<io::Result<RunBatch>>) {
    let res = open_run(path).and_then(|mut r| {
        let mut rec = Vec::new();
        loop {
            let mut b = RunBatch::default();
            while b.keys.len() < RUN_BATCH {
                let Some(key) = next_record(&mut r, &mut rec)? else {
                    break;
                };
                b.keys.push(key);
                b.recs.bytes.extend_from_slice(&rec);
                b.recs.ends.push(b.recs.bytes.len());
            }
            let done = b.keys.is_empty();
            if tx.send(Ok(b)).is_err() || done {
                return Ok(()); // receiver gone: the merge failed elsewhere
            }
        }
    });
    if let Err(e) = res {
        let _ = tx.send(Err(with_path(path, &e)));
    }
}

/// The merge's view of one run: its current batch and the next record in it.
struct RunCursor {
    rx: BatchRx,
    batch: RunBatch,
    i: usize,
}

impl RunCursor {
    fn new(rx: BatchRx) -> io::Result<Self> {
        let mut c = Self {
            rx,
            batch: RunBatch::default(),
            i: 0,
        };
        c.refill()?;
        Ok(c)
    }

    /// Next batch; a decoder that hung up without its empty end batch (it panicked) is an error.
    fn refill(&mut self) -> io::Result<()> {
        self.batch = self.rx.recv().map_err(|_| {
            io::Error::other("BAM merge: a run decoder stopped before the end of its run")
        })??;
        self.i = 0;
        Ok(())
    }

    fn head(&self) -> Option<(RunKey, &[u8])> {
        let (b, i) = (&self.batch, self.i);
        let start = i
            .checked_sub(1)
            .map_or(Some(0), |j| b.recs.ends.get(j).copied())?;
        Some((
            *b.keys.get(i)?,
            b.recs.bytes.get(start..*b.recs.ends.get(i)?)?,
        ))
    }

    fn advance(&mut self) -> io::Result<()> {
        self.i += 1;
        if self.i == self.batch.keys.len() {
            self.refill()?;
        }
        Ok(())
    }
}

/// K-way merge of sorted runs into `out`, packed in 4,096-record groups like the in-memory path.
/// Each run is inflated on its own thread, and each batch of groups is BGZF-compressed while the
/// next one is merged; groups are packed and written in order, so the bytes do not change.
// ponytail: one open file + 1 MiB buffer + thread per run (one run per 1M pairs); past ~1,000 runs
// (1B pairs) `ulimit -n 1024` is hit, so add a multi-pass merge if single BAMs ever get that large.
fn merge_runs(runs: &[PathBuf], out: &mut StreamingBamWriter<BufWriter<File>>) -> io::Result<()> {
    std::thread::scope(|s| {
        let mut cursors = Vec::with_capacity(runs.len());
        for p in runs {
            let (tx, rx) = sync_channel(2);
            s.spawn(move || decode_run(p, &tx));
            cursors.push(RunCursor::new(rx)?);
        }
        let mut heap: BinaryHeap<_> = (cursors.iter().enumerate())
            .filter_map(|(k, c)| c.head().map(|(key, _)| Reverse((key, k))))
            .collect();
        let mut pending = Vec::new();
        loop {
            let (batch, blocks) = pulsar_core::index::rayon::join(
                || fill_groups(&mut heap, &mut cursors),
                || compress_groups(&pending),
            );
            blocks?.iter().try_for_each(|b| out.write_raw(b))?;
            pending = batch?;
            if pending.is_empty() {
                return Ok(());
            }
        }
    })
}

/// Pop records in key order into up to [`GROUPS_PER_WRITE`] full groups (fewer, plus the partial
/// last group, once the runs are exhausted).
fn fill_groups(
    heap: &mut BinaryHeap<Reverse<(RunKey, usize)>>,
    cursors: &mut [RunCursor],
) -> io::Result<Vec<Group>> {
    let (mut groups, mut cur) = (Vec::with_capacity(GROUPS_PER_WRITE), Group::default());
    while groups.len() < GROUPS_PER_WRITE
        && let Some(Reverse((_, k))) = heap.pop()
    {
        let c = &mut cursors[k];
        if let Some((_, rec)) = c.head() {
            cur.bytes.extend_from_slice(rec);
            cur.ends.push(cur.bytes.len());
        }
        c.advance()?;
        if let Some((key, _)) = c.head() {
            heap.push(Reverse((key, k)));
        }
        if cur.ends.len() == GROUP {
            groups.push(std::mem::take(&mut cur));
        }
    }
    if !cur.ends.is_empty() {
        groups.push(cur);
    }
    Ok(groups)
}

/// BGZF-compress `groups` in parallel, one block list per group, in order.
fn compress_groups(groups: &[Group]) -> io::Result<Vec<Vec<u8>>> {
    groups
        .par_iter()
        .map(|g| {
            let mut packer = BgzfPacker::default();
            let mut start = 0;
            for &end in &g.ends {
                packer.push(&g.bytes[start..end])?;
                start = end;
            }
            packer.finish()
        })
        .collect()
}

fn open_run(path: &Path) -> io::Result<RunReader> {
    let file = BufReader::with_capacity(256 << 10, File::open(path)?);
    Ok(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
}

/// `e` with `path` in its message (spill I/O errors name the temp file, not only the BAM).
fn with_path(path: &Path, e: &io::Error) -> io::Error {
    io::Error::new(e.kind(), format!("{}: {e}", path.display()))
}

/// `/dev/*`, `/proc/*` or an existing path that is not itself a regular file (a symlink such as
/// `/dev/stdout` redirected to a file, a FIFO, a device): written in place through the path,
/// never renamed over it, and its runs go under the system temp dir.
fn is_special_file(out: &Path) -> bool {
    (out.starts_with("/dev") && !out.starts_with("/dev/shm")) // /dev/shm is a normal tmpfs
        || out.starts_with("/proc")
        || std::fs::symlink_metadata(out).is_ok_and(|m| !m.is_file())
}

/// `<out>.pulsar-sort.<pid>.<n>` (or `<temp dir>/pulsar-sort.<pid>.<n>` for a special output):
/// the spill directory; `n` counts writers in this process, so concurrent writers never share one.
fn spill_dir_for(out: &Path) -> PathBuf {
    static WRITERS: AtomicU64 = AtomicU64::new(0);
    let tag = format!(
        "pulsar-sort.{}.{}",
        std::process::id(),
        WRITERS.fetch_add(1, Ordering::Relaxed)
    );
    if is_special_file(out) {
        return std::env::temp_dir().join(tag);
    }
    let mut name = out.as_os_str().to_owned();
    name.push(format!(".{tag}"));
    PathBuf::from(name)
}

/// `<out>.partial`: the BAM is written here and renamed to `out` by `finish`.
fn partial_path(out: &Path) -> PathBuf {
    let mut name = out.as_os_str().to_owned();
    name.push(".partial");
    PathBuf::from(name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_min::write_paired_bam_file_with_rg_and_cl;
    use crate::fasta::FastaContig;
    use pulsar_core::aligner::MateAlignment;
    use pulsar_core::realign::RealignTier;
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::AlignedSpan;
    use std::io::Read;

    fn mate(chrom: u8, start: u32, is_rc: bool) -> MateAlignment {
        let span = AlignedSpan::new(start, start + 40, 40);
        MateAlignment::single_span(
            (chrom, is_rc, RealignTier::Tier0HammingVcf),
            (1, 0, 0, 0),
            (0, 40),
            span,
        )
    }

    /// 20 pairs: position ties across pairs, unmapped pairs, a single-end read, an unmapped mate,
    /// and one oversized unmapped read that spans several BGZF blocks.
    fn fixture() -> (Vec<FastqPair>, Vec<MatePair>) {
        let q: Vec<u8> = (0..40u8).map(|i| 33 + (i % 40)).collect();
        let r = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
        let mut pairs = Vec::new();
        let mut mates = Vec::new();
        for k in 0..20u32 {
            let mut p = FastqPair {
                id: format!("frag{k:02}"),
                r1: r,
                r2: r,
                q1: q.clone(),
                q2: q.clone(),
                long_seqs: None,
            };
            let m = match k % 5 {
                0 => (Some(mate(0, 500, false)), Some(mate(0, 700, true))), // ties every 5th pair
                1 => (None, None),
                2 => {
                    p.r2 = PackedRead2Bit::unpaired_empty();
                    (Some(mate(1, 100 + k, false)), None) // single-end
                }
                3 => (Some(mate(1, 9_000 - k * 7, true)), None), // mate unmapped
                _ => (
                    Some(mate(0, 3_000 - k * 11, false)),
                    Some(mate(1, 50 + k, true)),
                ),
            };
            pairs.push(p);
            mates.push(m);
        }
        let seq = vec![b'A'; 50_000];
        pairs[7] = FastqPair {
            id: "oversized".to_owned(),
            r1: PackedRead2Bit::from_ascii(&[], &[]),
            r2: PackedRead2Bit::from_ascii(b"ACGT", b"IIII"),
            q1: vec![b'I'; seq.len()],
            q2: b"IIII".to_vec(),
            long_seqs: Some(Box::new((seq, b"ACGT".to_vec()))),
        };
        mates[7] = (None, None);
        (pairs, mates)
    }

    fn contigs() -> Vec<FastaContig> {
        ["chr1", "chr2"]
            .map(|n| FastaContig {
                name: n.to_owned(),
                seq: b"ACGT".repeat(5_000),
            })
            .to_vec()
    }

    /// Write the fixture through `SortingBamWriter` in 3-pair chunks with `spill` pairs per run.
    fn write_sorted(path: &Path, spill: usize) -> io::Result<Vec<u8>> {
        let (pairs, mates) = fixture();
        let rg = (Some("@RG\tID:rg1\tSM:s"), Some("@PG\tID:pulsar"));
        let mut w =
            SortingBamWriter::create(path, &contigs(), rg, spill).map_err(io::Error::other)?;
        for (p, m) in pairs.chunks(3).zip(mates.chunks(3)) {
            w.push(&mut p.to_vec(), m)?;
        }
        w.finish()?;
        std::fs::read(path)
    }

    fn tmp(tag: &str) -> PathBuf {
        std::env::temp_dir().join(format!("pulsar_bam_sort_{tag}_{}.bam", std::process::id()))
    }

    #[test]
    fn spilled_runs_merge_to_the_same_bytes_as_one_in_memory_batch() -> io::Result<()> {
        let (pairs, mates) = fixture();
        let reference = tmp("ref");
        let rg = (Some("@RG\tID:rg1\tSM:s"), Some("@PG\tID:pulsar"));
        write_paired_bam_file_with_rg_and_cl(&reference, &contigs(), &pairs, &mates, rg)
            .map_err(io::Error::other)?;
        let want = std::fs::read(&reference)?;
        for spill in [1, 3, 4, 7, 20, 1_000] {
            let p = tmp(&format!("s{spill}"));
            let got = write_sorted(&p, spill)?;
            let _ = std::fs::remove_file(&p);
            assert_eq!(got, want, "spill_pairs = {spill}");
        }
        let _ = std::fs::remove_file(&reference);
        Ok(())
    }

    #[test]
    fn spilled_output_is_coordinate_sorted_with_so_coordinate_header() -> io::Result<()> {
        let p = tmp("order");
        let bam = write_sorted(&p, 2)?;
        let _ = std::fs::remove_file(&p);
        let mut raw = Vec::new();
        flate2::read::MultiGzDecoder::new(bam.as_slice()).read_to_end(&mut raw)?;
        let text = String::from_utf8_lossy(&raw[..300]);
        assert!(text.contains("SO:coordinate") && !text.contains("SO:unsorted"));
        let l_text = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
        let mut at = 8 + l_text;
        let n_ref = u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
        at += 4;
        for _ in 0..n_ref {
            let l_name =
                u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
            at += 4 + l_name + 4;
        }
        let mut keys = Vec::new();
        while at < raw.len() {
            let i32_at =
                |o: usize| i32::from_le_bytes([raw[o], raw[o + 1], raw[o + 2], raw[o + 3]]);
            let block =
                u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
            let (ref_id, pos) = (i32_at(at + 4), i32_at(at + 8));
            keys.push((ref_id < 0, ref_id, pos));
            at += 4 + block;
        }
        assert_eq!(
            keys.len(),
            37,
            "every record written once (3 single-end of 20 pairs)"
        );
        assert!(
            keys.windows(2).all(|w| w[0] <= w[1]),
            "coordinate order: {keys:?}"
        );
        Ok(())
    }

    #[test]
    fn non_file_output_spills_under_temp_dir_and_mismatched_batches_are_rejected() -> io::Result<()>
    {
        let dev_null = Path::new("/dev/null");
        // `-o /dev/stdout > x.bam`: the symlink resolves to a regular file, still not ours to rename.
        for special in [
            dev_null,
            Path::new("/dev/stdout"),
            Path::new("/proc/self/fd/1"),
        ] {
            assert!(is_special_file(special), "{}", special.display());
            assert!(spill_dir_for(special).starts_with(std::env::temp_dir()));
        }
        assert!(
            !is_special_file(Path::new("/dev/shm/x.bam")),
            "tmpfs paths are regular outputs"
        );
        // `-o link.bam` with link.bam -> real.bam: written through the link, never renamed over it.
        let (real, link) = (tmp("real"), tmp("link"));
        std::fs::write(&real, b"")?;
        let _ = std::fs::remove_file(&link);
        std::os::unix::fs::symlink(&real, &link)?;
        assert!(
            is_special_file(&link),
            "symlinked output is written in place"
        );
        let _ = (std::fs::remove_file(&link), std::fs::remove_file(&real));
        let (pairs, mates) = fixture();
        let open = || {
            SortingBamWriter::create(dev_null, &contigs(), (None, None), 2)
                .map_err(io::Error::other)
        };
        let (mut w, other) = (open()?, open()?);
        assert_ne!(
            w.spill.dir, other.spill.dir,
            "concurrent writers get their own runs"
        );
        w.push(&mut pairs.clone(), &mates)?;
        drop(other);
        assert!(
            w.spill.dir.exists(),
            "dropping another writer keeps these runs"
        );
        assert!(w.push(&mut pairs.clone(), &mates[..1]).is_err());
        w.finish()
    }

    #[test]
    fn a_truncated_run_fails_the_merge_instead_of_truncating_the_bam() -> io::Result<()> {
        let p = tmp("truncated");
        let (pairs, mates) = fixture();
        let mut w =
            SortingBamWriter::create(&p, &contigs(), (None, None), 4).map_err(io::Error::other)?;
        for (p, m) in pairs.chunks(4).zip(mates.chunks(4)) {
            w.push(&mut p.to_vec(), m)?;
        }
        let run = w.spill.dir.join("run_1");
        let bytes = std::fs::read(&run)?;
        std::fs::write(&run, &bytes[..bytes.len() >> 1])?;
        let res = w.finish();
        assert!(res.is_err(), "merge must fail on a truncated run");
        assert!(!p.exists(), "no BAM is published");
        Ok(())
    }

    #[test]
    fn spill_directory_is_removed_after_finish_and_after_drop() -> io::Result<()> {
        let p = tmp("cleanup");
        write_sorted(&p, 2)?;
        let partial = partial_path(&p);
        let prefix = format!("{}.pulsar-sort.", p.display());
        let leftovers = std::fs::read_dir(std::env::temp_dir())?
            .flatten()
            .filter(|e| e.path().display().to_string().starts_with(&prefix))
            .count();
        assert_eq!(leftovers, 0, "finish removes its runs");
        assert!(
            p.exists() && !partial.exists(),
            "finish renames the partial BAM"
        );
        std::fs::remove_file(&p)?;
        let (pairs, mates) = fixture();
        let mut w =
            SortingBamWriter::create(&p, &contigs(), (None, None), 2).map_err(io::Error::other)?;
        w.push(&mut pairs.clone(), &mates)?;
        let dir = w.spill.dir.clone();
        assert!(dir.exists(), "runs spilled");
        assert!(
            !p.exists() && partial.exists(),
            "no complete-looking BAM before finish"
        );
        let run = std::fs::read(dir.join("run_0"))?;
        assert_eq!(
            run.get(..2),
            Some(&[0x1f, 0x8b][..]),
            "runs are gzip members"
        );
        drop(w);
        assert!(!dir.exists(), "dropped writer removes its runs");
        assert!(
            !p.exists() && !partial.exists(),
            "dropped writer removes its partial BAM"
        );
        Ok(())
    }
}
