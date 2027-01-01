//! K-way merge of the sorted [`SpillRuns`] of `bam_sort` and `cram_sort` into the output: runs
//! inflate in parallel on the caller's Rayon pool (zero extra OS threads) and each batch of groups
//! is encoded while the next is merged; order and grouping are those of the in-memory writers.

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::PathBuf;
use std::sync::OnceLock;
use std::time::Instant;

use flate2::bufread::MultiGzDecoder;

use pulsar_core::index::rayon::{self, prelude::*};

use crate::partial_file::with_path;
use crate::retry_io::RetryIo;
use crate::spill::{Extent, ExtentReader, GROUP, GROUPS_PER_WRITE, RunKey, SpillRuns};

type RunReader<'a> = BufReader<MultiGzDecoder<BufReader<RetryIo<ExtentReader<'a>>>>>;

const MIN_RUN_BATCH: usize = 1_024;
const MAX_RUN_BATCH: usize = 16_384;
/// Global decoded-record buffer budget across all live cursors (bounds RSS on SR, LR, and >1k runs).
const GLOBAL_BATCH_BYTES: usize = 64 << 20;
const MIN_RUN_BYTES: usize = 32 << 10;
const MAX_RUN_BYTES: usize = 4 << 20;

/// Per-cursor refill target computed from wave size, live runs, and the global byte cap.
#[derive(Clone, Copy)]
struct BatchBudget {
    max_recs: usize,
    max_bytes: usize,
}

fn batch_budget(n_groups: usize, group_size: usize, live_runs: usize) -> BatchBudget {
    let live = live_runs.max(1);
    let wave_recs = n_groups.saturating_mul(group_size);
    BatchBudget {
        max_recs: wave_recs.div_ceil(live).clamp(MIN_RUN_BATCH, MAX_RUN_BATCH),
        max_bytes: GLOBAL_BATCH_BYTES
            .div_ceil(live)
            .clamp(MIN_RUN_BYTES, MAX_RUN_BYTES),
    }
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
pub(crate) struct Group {
    bytes: Vec<u8>,
    ends: Vec<usize>,
}

impl Group {
    /// The records, in merge order.
    pub(crate) fn records(&self) -> impl ExactSizeIterator<Item = &[u8]> {
        let mut start = 0;
        self.ends.iter().map(move |&end| {
            let rec = &self.bytes[start..end];
            start = end;
            rec
        })
    }
}

/// A record's place in the output order: runs with equal keys follow run order.
type Ref = (RunKey, usize, usize); // (key, run, index in the run's buffer)

/// Buffered records of one run, topped up in parallel on the caller's Rayon pool.
#[derive(Default)]
struct RunBatch {
    keys: Vec<RunKey>,
    recs: Group,
}

fn stage_timers_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| {
        std::env::var("PULSAR_STAGE_TIMERS").is_ok_and(|v| !v.is_empty() && v != "0")
    })
}

#[derive(Default)]
struct MergeTimers {
    enabled: bool,
    runs: usize,
    waves: u64,
    open_ns: u64,
    refill_ns: u64,
    fill_groups_ns: u64,
    encode_write_ns: u64,
    merge_stall_ns: u64,
    total_ns: u64,
}

impl MergeTimers {
    fn new(runs: usize) -> Self {
        Self {
            enabled: stage_timers_enabled(),
            runs,
            ..Self::default()
        }
    }

    fn record_wave(&mut self, fill_ns: u64, right_ns: u64) {
        if !self.enabled {
            return;
        }
        self.waves += 1;
        self.fill_groups_ns = self.fill_groups_ns.saturating_add(fill_ns);
        self.encode_write_ns = self.encode_write_ns.saturating_add(right_ns);
        self.merge_stall_ns = self
            .merge_stall_ns
            .saturating_add(fill_ns.saturating_sub(right_ns));
    }

    #[expect(
        clippy::print_stderr,
        reason = "opt-in PULSAR_STAGE_TIMERS diagnostics go to stderr"
    )]
    #[allow(
        clippy::cast_precision_loss,
        reason = "diagnostic millisecond formatting"
    )]
    fn report(&self) {
        if !self.enabled {
            return;
        }
        let ms = |ns: u64| ns as f64 / 1e6;
        eprintln!(
            "[stage-timer] bam_merge runs={} waves={} total_ms={:.3} open_ms={:.3} \
             fill_groups_ms={:.3} refill_ms={:.3} encode_write_ms={:.3} merge_stall_ms={:.3}",
            self.runs,
            self.waves,
            ms(self.total_ns),
            ms(self.open_ns),
            ms(self.fill_groups_ns),
            ms(self.refill_ns),
            ms(self.encode_write_ns),
            ms(self.merge_stall_ns),
        );
    }
}

fn elapsed_ns(t: Instant) -> u64 {
    u64::try_from(t.elapsed().as_nanos()).unwrap_or(u64::MAX)
}

/// The merge's view of one run: its inflater (dropped at EOF), buffered records, and scratch `rec`.
struct RunCursor<'a> {
    name: PathBuf,
    reader: Option<RunReader<'a>>,
    batch: RunBatch,
    i: usize,
    rec: Vec<u8>,
}

impl<'a> RunCursor<'a> {
    fn open(name: PathBuf, file: &'a File, ext: Extent, budget: BatchBudget) -> io::Result<Self> {
        let mut c = Self {
            name,
            reader: Some(open_run(file, ext)),
            batch: RunBatch::default(),
            i: 0,
            rec: Vec::new(),
        };
        c.fill_more(budget)?;
        Ok(c)
    }

    fn is_empty(&self) -> bool {
        self.i >= self.batch.keys.len()
    }

    fn compact(&mut self) {
        if self.i == 0 {
            return;
        }
        let len = self.batch.keys.len();
        if self.i >= len {
            self.batch.keys.clear();
            self.batch.recs.bytes.clear();
            self.batch.recs.ends.clear();
            self.i = 0;
            return;
        }
        let rem = len - self.i;
        let off = self.batch.recs.ends[self.i - 1];
        let byte_rem = self.batch.recs.bytes.len() - off;
        self.batch.keys.copy_within(self.i.., 0);
        self.batch.keys.truncate(rem);
        self.batch.recs.bytes.copy_within(off.., 0);
        self.batch.recs.bytes.truncate(byte_rem);
        self.batch.recs.ends.copy_within(self.i.., 0);
        self.batch.recs.ends.truncate(rem);
        for e in &mut self.batch.recs.ends {
            *e -= off;
        }
        self.i = 0;
    }

    /// Top up once half the buffer is used: if a few dense runs set the pace, moving the rest of
    /// every other buffer forward in each round would cost more than the merge itself.
    fn fill_more(&mut self, budget: BatchBudget) -> io::Result<()> {
        if self.i < self.batch.keys.len().div_ceil(2) {
            return Ok(());
        }
        self.compact();
        let Some(r) = self.reader.as_mut() else {
            if self.is_empty() {
                self.release_exhausted();
            }
            return Ok(());
        };
        while self.batch.keys.is_empty()
            || (self.batch.keys.len() < budget.max_recs
                && self.batch.recs.bytes.len() < budget.max_bytes)
        {
            match next_record(r, &mut self.rec) {
                Ok(Some(key)) => {
                    self.batch.keys.push(key);
                    self.batch.recs.bytes.extend_from_slice(&self.rec);
                    self.batch.recs.ends.push(self.batch.recs.bytes.len());
                }
                Ok(None) => {
                    self.reader = None; // release inflate buffers immediately at EOF
                    if self.batch.keys.is_empty() {
                        self.release_exhausted();
                    }
                    break;
                }
                Err(e) => return Err(with_path(&self.name, &e)),
            }
        }
        Ok(())
    }

    /// Index after the last buffered record that sorts at or before `bound` (`None`: take all).
    fn ready_end(&self, run: usize, bound: Option<(RunKey, usize)>) -> usize {
        let n = self.batch.keys.len();
        bound.map_or(n, |b| {
            self.i + self.batch.keys[self.i..].partition_point(|&key| (key, run) <= b)
        })
    }

    fn record(&self, i: usize) -> &[u8] {
        let ends = &self.batch.recs.ends;
        let start = i.checked_sub(1).map_or(0, |j| ends[j]);
        &self.batch.recs.bytes[start..ends[i]]
    }

    fn release_exhausted(&mut self) {
        self.batch = RunBatch::default();
        self.rec = Vec::new();
        self.i = 0;
    }
}

/// K-way merge of `spill` in 4,096-record groups like the in-memory path: `encode` turns a group
/// into its output bytes, which `write` receives in order. Runs inflate in parallel on the
/// caller's Rayon pool (no extra OS threads) from one shared scratch fd via positional `read_at`.
pub(crate) fn merge_runs(
    spill: &SpillRuns,
    encode: impl Fn(&Group) -> io::Result<Vec<u8>> + Sync,
    mut write: impl FnMut(&[u8]) -> io::Result<()> + Send,
) -> io::Result<()> {
    merge_runs_typed(spill, GROUP, encode, |b| write(b))
}

/// Typed k-way merge with explicit `group_size` (e.g. `GROUP` for short reads, smaller for long
/// reads to cap in-flight memory) and arbitrary encoded group payload `T` (e.g. BGZF + BAI spans).
pub(crate) fn merge_runs_typed<T: Send + Sync>(
    spill: &SpillRuns,
    group_size: usize,
    encode: impl Fn(&Group) -> io::Result<T> + Sync,
    mut write: impl FnMut(&T) -> io::Result<()> + Send,
) -> io::Result<()> {
    let Some(file) = spill.file() else {
        return Ok(());
    };
    let run_specs: Vec<(PathBuf, Extent)> = spill
        .extents()
        .iter()
        .enumerate()
        .map(|(k, &ext)| (spill.run_path(k), ext))
        .collect();
    let mut timers = MergeTimers::new(run_specs.len());
    let t_total = timers.enabled.then(Instant::now);
    // ~4 groups per thread, so the last wave of a batch's compression leaves few cores idle.
    let n_groups = (4 * rayon::current_num_threads()).max(GROUPS_PER_WRITE);
    let init_budget = batch_budget(n_groups, group_size, run_specs.len());
    let mut cursors: Vec<RunCursor<'_>> = run_specs
        .into_par_iter()
        .map(|(name, ext)| RunCursor::open(name, file, ext, init_budget))
        .collect::<io::Result<_>>()?;
    if let Some(t) = t_total {
        timers.open_ns = elapsed_ns(t);
    }
    let mut partial = Group::default();
    let (mut pending, mut compressed): (_, Vec<T>) = (Vec::new(), Vec::new());
    let timed = timers.enabled;
    loop {
        let ((batch, fill_ns), ((blocks, written), right_ns)) = rayon::join(
            || {
                let t0 = timed.then(Instant::now);
                let shape = (n_groups, group_size);
                let groups = fill_groups(&mut cursors, &mut partial, shape, &mut timers);
                (groups, t0.map_or(0, elapsed_ns))
            },
            || {
                let t0 = timed.then(Instant::now);
                let res = rayon::join(
                    || pending.par_iter().map(&encode).collect::<io::Result<_>>(),
                    || compressed.iter().try_for_each(&mut write),
                );
                (res, t0.map_or(0, elapsed_ns))
            },
        );
        timers.record_wave(fill_ns, right_ns);
        written?;
        compressed = blocks?;
        pending = batch?;
        if pending.is_empty() {
            let res = compressed.iter().try_for_each(&mut write);
            if let Some(t) = t_total {
                timers.total_ns = elapsed_ns(t);
            }
            timers.report();
            return res;
        }
    }
}

fn count_live(cursors: &[RunCursor<'_>]) -> usize {
    cursors.iter().filter(|c| c.reader.is_some()).count()
}

/// The next `n_groups` or more full groups (fewer, plus the last partial one, once the runs are
/// exhausted). Each round tops up every run, then sorts and copies, in parallel, all records up to
/// the smallest last buffered key of an unfinished run: nothing still on disk sorts before those.
/// `partial` carries an incomplete group to the next round.
fn fill_groups(
    cursors: &mut [RunCursor<'_>],
    partial: &mut Group,
    (n_groups, group_size): (usize, usize),
    timers: &mut MergeTimers,
) -> io::Result<Vec<Group>> {
    let mut groups = Vec::with_capacity(n_groups);
    while groups.len() < n_groups {
        let t0 = timers.enabled.then(Instant::now);
        let budget = batch_budget(n_groups, group_size, count_live(cursors));
        cursors
            .par_iter_mut()
            .try_for_each(|c| c.fill_more(budget))?;
        timers.refill_ns += t0.map_or(0, elapsed_ns);
        let bound = (cursors.iter().enumerate())
            .filter(|(_, c)| c.reader.is_some())
            .filter_map(|(k, c)| Some((*c.batch.keys.last()?, k)))
            .min();
        let mut order: Vec<Ref> = (cursors.par_iter().enumerate())
            .flat_map_iter(|(k, c)| {
                (c.i..c.ready_end(k, bound)).map(move |i| (c.batch.keys[i], k, i))
            })
            .collect();
        if order.is_empty() {
            if bound.is_some() {
                // Damaged keys can sort below every ready record before the member's CRC is read.
                return Err(io::Error::other(
                    "sort scratch file is damaged: keys out of order",
                ));
            }
            if !partial.ends.is_empty() {
                groups.push(std::mem::take(partial));
            }
            break;
        }
        order.par_sort_unstable();
        append_groups(&mut groups, partial, (cursors, &order), group_size);
        cursors
            .par_iter_mut()
            .enumerate()
            .for_each(|(k, c)| c.i = c.ready_end(k, bound));
    }
    Ok(groups)
}

/// Copy the records of `order` into `partial` until it is full, then into further groups in
/// parallel; an incomplete last group becomes the new `partial`.
fn append_groups(
    groups: &mut Vec<Group>,
    partial: &mut Group,
    (cursors, order): (&[RunCursor<'_>], &[Ref]),
    group_size: usize,
) {
    let copy = |g: &mut Group, refs: &[Ref]| {
        for &(_, k, i) in refs {
            g.bytes.extend_from_slice(cursors[k].record(i));
            g.ends.push(g.bytes.len());
        }
    };
    let (head, rest) = order.split_at(order.len().min(group_size - partial.ends.len()));
    copy(partial, head);
    if partial.ends.len() < group_size {
        return;
    }
    groups.push(std::mem::take(partial));
    groups.par_extend(rest.par_chunks(group_size).map(|refs| {
        let mut g = Group::default();
        copy(&mut g, refs);
        g
    }));
    if let Some(g) = groups.pop_if(|g| g.ends.len() < group_size) {
        *partial = g;
    }
}

/// Open one run extent on the shared scratch file via positional `read_at` (`pread`).
fn open_run(file: &File, ext: Extent) -> RunReader<'_> {
    let reader = BufReader::with_capacity(32 << 10, RetryIo::new(ExtentReader::new(file, ext)));
    BufReader::with_capacity(32 << 10, MultiGzDecoder::new(reader))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spill::{gzip_member, push_run_entry};
    use std::io::Write;
    use std::path::Path;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[cfg(target_os = "linux")]
    fn process_os_threads() -> Option<usize> {
        let status = std::fs::read_to_string("/proc/self/status").ok()?;
        status
            .lines()
            .find_map(|l| l.strip_prefix("Threads:")?.trim().parse().ok())
    }

    fn build_interleaved_runs(
        n_runs: usize,
        recs_per_run: usize,
    ) -> io::Result<(SpillRuns, Vec<u32>)> {
        let (mut spill, mut want) = (SpillRuns::new(Path::new("/dev/null"), None), Vec::new());
        for k in 0..n_runs {
            let mut raw = Vec::new();
            for j in 0..recs_per_run {
                let pos = u32::try_from(j * n_runs + k).map_err(io::Error::other)?;
                let idx = u64::try_from(k * recs_per_run + j).map_err(io::Error::other)?;
                push_run_entry(&mut raw, (0u8, pos, idx, false), &pos.to_le_bytes())?;
                want.push(pos);
            }
            let gz = gzip_member(&raw)?;
            spill.spill(false, move |w| w.write_all(&gz))?;
        }
        want.sort_unstable();
        Ok((spill, want))
    }

    /// Key ties across runs follow run order, runs of very different key ranges and lengths end at
    /// different times, and every group but the last is full.
    #[test]
    fn skewed_runs_with_tied_keys_merge_in_run_order_and_full_groups() -> io::Result<()> {
        // (first key, records per key, records): ties inside and across runs, a low-key run that
        // alone bounds the first rounds, and one that outlasts all others.
        let shapes = [
            (5u32, 3u32, 4_000u32),
            (5, 2, 9_000),
            (0, 9_000, 9_000),
            (900, 1, 20_000),
        ];
        let (mut spill, mut want) = (SpillRuns::new(Path::new("/dev/null"), None), Vec::new());
        for (run, &(first, per_key, n)) in (0u32..).zip(&shapes) {
            let mut raw = Vec::new();
            for j in 0..n {
                let pos = first + j.div_euclid(per_key);
                let rec = [pos, run, j].map(u32::to_le_bytes).concat();
                push_run_entry(&mut raw, (0, pos, 0, false), &rec)?;
                want.push([pos, run, j]);
            }
            let gz = gzip_member(&raw)?;
            spill.spill(false, move |w| w.write_all(&gz))?;
        }
        want.sort_unstable();
        let want: Vec<Vec<u8>> = (want.iter())
            .map(|r| r.map(u32::to_le_bytes).concat())
            .collect();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .map_err(io::Error::other)?;
        pool.install(move || {
            let spill = spill;
            for group_size in [1, 17, 4_096, 50_000] {
                let (mut got, mut sizes) = (Vec::new(), Vec::new());
                merge_runs_typed(
                    &spill,
                    group_size,
                    |g| Ok(g.records().map(<[u8]>::to_vec).collect::<Vec<_>>()),
                    |recs| {
                        sizes.push(recs.len());
                        got.extend_from_slice(recs);
                        Ok(())
                    },
                )?;
                assert!(got == want, "record order at group size {group_size}");
                let full: Vec<usize> = want.chunks(group_size).map(<[_]>::len).collect();
                assert_eq!(sizes, full, "group boundaries at group size {group_size}");
            }
            Ok(())
        })
    }

    /// Lost (zeroed) scratch data reads as low keys: the merge must fail, not stop early with `Ok`.
    #[test]
    fn a_zeroed_hole_in_an_unmapped_run_is_an_error() -> io::Result<()> {
        let mut raw = Vec::new();
        for i in 0..3_000 {
            push_run_entry(&mut raw, (u8::MAX, u32::MAX, i, false), b"read")?;
        }
        let gz = gzip_member(&raw)?;
        let mut spill = SpillRuns::new(Path::new("/dev/null"), None);
        spill.spill(false, move |w| w.write_all(&gz))?;
        let file = spill.file().ok_or_else(|| io::Error::other("no file"))?;
        std::os::unix::fs::FileExt::write_all_at(file, &[0; 6_000], 18_000)?;
        let merged = merge_runs_typed(&spill, 1, |_| Ok(()), |()| Ok(()));
        assert!(merged.is_err(), "a damaged run must not end the merge");
        Ok(())
    }

    /// A run that gave up only a few records keeps its buffer in place; it refills from half on.
    #[test]
    fn a_run_is_topped_up_only_after_half_its_buffer_is_used() -> io::Result<()> {
        let (spill, _) = build_interleaved_runs(1, 3_000)?;
        let file = spill.file().ok_or_else(|| io::Error::other("no file"))?;
        let budget = batch_budget(1, 1, 1); // 1,024 records
        let mut c = RunCursor::open(spill.run_path(0), file, spill.extents()[0], budget)?;
        for (used, left_used) in [(511, 511), (512, 0), (1_024, 0)] {
            let next = c.batch.keys.get(used).copied();
            c.i = used;
            c.fill_more(budget)?;
            assert_eq!((c.i, c.batch.keys.len()), (left_used, 1_024));
            assert!(next.is_none() || c.batch.keys.get(c.i).copied() == next);
        }
        Ok(())
    }

    /// Merging many spill runs must stay inside the caller's Rayon pool (no per-run OS threads)
    /// and emit records in exact global key order across multiple refill waves.
    #[test]
    fn many_runs_merge_in_exact_order_without_spawning_per_run_threads() -> io::Result<()> {
        let (spill, want) = build_interleaved_runs(64, 320)?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .map_err(io::Error::other)?;
        let peak_threads = AtomicUsize::new(0);
        let mut got: Vec<u32> = Vec::with_capacity(want.len());
        let (base_threads, peak, got) = pool.install(move || {
            let spill = spill;
            #[cfg(target_os = "linux")]
            let before = process_os_threads().unwrap_or(0);
            #[cfg(not(target_os = "linux"))]
            let before = 0usize;
            merge_runs_typed(
                &spill,
                17,
                |g| {
                    #[cfg(target_os = "linux")]
                    if let Some(t) = process_os_threads() {
                        peak_threads.fetch_max(t, Ordering::Relaxed);
                    }
                    Ok(g.records().map(<[u8]>::to_vec).collect::<Vec<_>>())
                },
                |recs| {
                    for r in recs {
                        let arr: [u8; 4] = r.as_slice().try_into().map_err(io::Error::other)?;
                        got.push(u32::from_le_bytes(arr));
                    }
                    Ok(())
                },
            )?;
            Ok::<_, io::Error>((before, peak_threads.load(Ordering::Relaxed), got))
        })?;
        assert_eq!(got, want, "exact merge order across 64 runs");
        #[cfg(target_os = "linux")]
        assert!(
            peak <= base_threads + 16,
            "OS thread explosion during 64-run merge: before={base_threads}, peak={peak}"
        );
        Ok(())
    }
}
