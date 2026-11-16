//! K-way merge of `bam_sort`'s sorted runs into the BAM: each run inflates on its own thread and
//! each batch of BGZF groups compresses while the next is merged; order and packing are unchanged.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use flate2::bufread::MultiGzDecoder;

use pulsar_core::index::rayon::{self, prelude::*};

use crate::bam_min::BgzfPacker;
use crate::bam_sort::{BamOut, GROUP, GROUPS_PER_WRITE, with_path};
use crate::retry_io::RetryIo;

/// `(chrom, start, global pair index, is_r2)`: the in-memory writer's sort key, made global.
type RunKey = (u8, u32, u64, bool);
type RunReader = BufReader<MultiGzDecoder<BufReader<RetryIo<File>>>>;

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
const RUN_BATCH: usize = 256; // x3 in flight per run: ~0.3 MB of 2x150 records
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
/// Each run is inflated on its own thread; batch k+1 is merged while batch k is BGZF-compressed and
/// batch k-1 is written. Groups are packed and written in order, so the bytes do not change.
// ponytail: one open file + 1 MiB buffer + thread per run (one run per 1M pairs); past ~1,000 runs
// (1B pairs) `ulimit -n 1024` is hit, so add a multi-pass merge if single BAMs ever get that large.
pub(crate) fn merge_runs(runs: &[PathBuf], out: &mut BamOut) -> io::Result<()> {
    std::thread::scope(|s| {
        let mut cursors = Vec::with_capacity(runs.len());
        for p in runs {
            let (tx, rx) = sync_channel(2);
            std::thread::Builder::new().spawn_scoped(s, move || decode_run(p, &tx))?;
            cursors.push(RunCursor::new(rx)?);
        }
        let mut heap: BinaryHeap<_> = (cursors.iter().enumerate())
            .filter_map(|(k, c)| c.head().map(|(key, _)| Reverse((key, k))))
            .collect();
        // ~4 groups per thread, so the last wave of a batch's compression leaves few cores idle.
        let n_groups = (4 * rayon::current_num_threads()).max(GROUPS_PER_WRITE);
        let (mut pending, mut compressed): (_, Vec<Vec<u8>>) = (Vec::new(), Vec::new());
        loop {
            let (batch, (blocks, written)) = rayon::join(
                || fill_groups(&mut heap, &mut cursors, n_groups),
                || {
                    rayon::join(
                        || compress_groups(&pending),
                        || compressed.iter().try_for_each(|b| out.write_raw(b)),
                    )
                },
            );
            written?;
            compressed = blocks?;
            pending = batch?;
            if pending.is_empty() {
                return compressed.iter().try_for_each(|b| out.write_raw(b));
            }
        }
    })
}

/// Pop records in key order into up to `n_groups` full groups (fewer, plus the partial last group,
/// once the runs are exhausted).
fn fill_groups(
    heap: &mut BinaryHeap<Reverse<(RunKey, usize)>>,
    cursors: &mut [RunCursor],
    n_groups: usize,
) -> io::Result<Vec<Group>> {
    let (mut groups, mut cur) = (Vec::with_capacity(n_groups), Group::default());
    while groups.len() < n_groups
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
    let file = BufReader::with_capacity(256 << 10, RetryIo::new(File::open(path)?));
    Ok(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
}
