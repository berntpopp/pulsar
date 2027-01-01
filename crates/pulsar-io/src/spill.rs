//! Sorted runs of the external merge sorts (BAM, PCRM) in a single unlinked scratch file.
//!
//! A run is a contiguous byte extent of fast gzip members holding `[key][len][record]` entries in
//! key order (~3x smaller than raw). All runs share one unlinked scratch `File` addressed via
//! positional `write_at`/`read_at`, so file descriptor usage stays O(1) even past 1,000 runs and
//! the kernel reclaims the space however the process ends.

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::os::unix::fs::FileExt as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError, sync_channel};
use std::time::Duration;

use flate2::Compression;
use flate2::write::GzEncoder;
use pulsar_core::index::rayon::{self, Yield};

use crate::partial_file::{create_unlinked, scratch_path_in, with_path};
use crate::retry_io::RetryIo;

/// Records per output packing group, and groups encoded in parallel per write.
pub(crate) const GROUP: usize = 4_096;
pub(crate) const GROUPS_PER_WRITE: usize = 32;

/// `(chrom, start, global pair index, is_r2)`: the in-memory writers' sort key, made global.
pub(crate) type RunKey = (u8, u32, u64, bool);
pub(crate) type RunWriter = BufWriter<RetryIo<PositionalWriter>>;

/// Byte range `[off, off + len)` of one sorted run inside the shared scratch file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Extent {
    pub(crate) off: u64,
    pub(crate) len: u64,
}

/// Positional writer appending sequentially via `FileExt::write_at` from a fixed starting offset.
#[derive(Debug)]
pub(crate) struct PositionalWriter {
    file: File,
    off: u64,
    written: u64,
}

impl PositionalWriter {
    const fn new(file: File, off: u64) -> Self {
        Self {
            file,
            off,
            written: 0,
        }
    }

    const fn written(&self) -> u64 {
        self.written
    }
}

impl Write for PositionalWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.file.write_at(buf, self.off)?;
        let n_u64 = u64::try_from(n).map_err(io::Error::other)?;
        self.off = self
            .off
            .checked_add(n_u64)
            .ok_or_else(|| io::Error::other("spill file offset overflow"))?;
        self.written = self
            .written
            .checked_add(n_u64)
            .ok_or_else(|| io::Error::other("spill run length overflow"))?;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Positional `Read` view of a single [`Extent`] on a shared `&File` via `FileExt::read_at`.
#[derive(Debug)]
pub(crate) struct ExtentReader<'a> {
    file: &'a File,
    pos: u64,
    end: u64,
}

impl<'a> ExtentReader<'a> {
    pub(crate) const fn new(file: &'a File, ext: Extent) -> Self {
        Self {
            file,
            pos: ext.off,
            end: ext.off.saturating_add(ext.len),
        }
    }
}

impl Read for ExtentReader<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let rem = self.end.saturating_sub(self.pos);
        if rem == 0 || buf.is_empty() {
            return Ok(0);
        }
        let max = usize::try_from(rem).unwrap_or(usize::MAX).min(buf.len());
        let n = self.file.read_at(&mut buf[..max], self.pos)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated spill extent",
            ));
        }
        let n_u64 = u64::try_from(n).map_err(io::Error::other)?;
        self.pos = self.pos.saturating_add(n_u64);
        Ok(n)
    }
}

/// The runs written so far in one unlinked scratch file, with at most one still in flight.
#[derive(Debug)]
pub(crate) struct SpillRuns {
    prefix: PathBuf,
    file: Option<File>,
    extents: Vec<Extent>,
    next_off: u64,
    in_flight: Option<(u64, Receiver<io::Result<u64>>)>,
}

impl SpillRuns {
    pub(crate) fn new(out: &Path, scratch_dir: Option<&Path>) -> Self {
        Self {
            prefix: spill_prefix(out, scratch_dir),
            file: None,
            extents: Vec::new(),
            next_off: 0,
            in_flight: None,
        }
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.extents.is_empty() && self.in_flight.is_none()
    }

    pub(crate) const fn file(&self) -> Option<&File> {
        self.file.as_ref()
    }

    pub(crate) fn extents(&self) -> &[Extent] {
        &self.extents
    }

    /// The (already unlinked) name of run `k`, for error messages.
    pub(crate) fn run_path(&self, k: usize) -> PathBuf {
        let mut name = self.prefix.clone().into_os_string();
        name.push(format!(".run_{k}"));
        PathBuf::from(name)
    }

    /// Add a run filled by `write`, in a Rayon task (`background`) or here, after the run still in
    /// flight: at most one extra buffer is in memory. A failed background run fails the next
    /// `spill` or `wait`.
    pub(crate) fn spill(
        &mut self,
        background: bool,
        write: impl FnOnce(&mut RunWriter) -> io::Result<()> + Send + 'static,
    ) -> io::Result<()> {
        self.wait()?;
        let clone = match self.file.as_ref() {
            Some(f) => f.try_clone()?,
            None => self
                .file
                .insert(create_unlinked(&self.prefix)?)
                .try_clone()?,
        };
        let path = self.run_path(self.extents.len());
        let start_off = self.next_off;
        let pw = PositionalWriter::new(clone, start_off);
        let mut w = BufWriter::with_capacity(4 << 20, RetryIo::new(pw));
        let job = move || {
            write(&mut w)
                .and_then(|()| w.flush())
                .map_err(|e| with_path(&path, &e))?;
            let inner = w
                .into_inner()
                .map_err(|e| with_path(&path, &e.into_error()))?
                .into_inner();
            Ok(inner.written())
        };
        if !background {
            let len = job()?;
            return self.record_extent(start_off, len);
        }
        let (tx, rx) = sync_channel(1);
        rayon::spawn(move || drop(tx.send(job())));
        self.in_flight = Some((start_off, rx));
        Ok(())
    }

    /// Wait for the run being written; a worker thread runs other Rayon jobs meanwhile (the run's
    /// own task among them, so this cannot deadlock a 1-thread pool).
    pub(crate) fn wait(&mut self) -> io::Result<()> {
        let Some((start_off, rx)) = self.in_flight.take() else {
            return Ok(());
        };
        loop {
            match rx.try_recv() {
                Ok(res) => return self.record_extent(start_off, res?),
                Err(TryRecvError::Disconnected) => {
                    return Err(io::Error::other("spill: the run writer stopped"));
                }
                Err(TryRecvError::Empty) => {
                    if rayon::yield_now() != Some(Yield::Executed) {
                        std::thread::sleep(Duration::from_micros(200));
                    }
                }
            }
        }
    }

    fn record_extent(&mut self, off: u64, len: u64) -> io::Result<()> {
        self.next_off = off
            .checked_add(len)
            .ok_or_else(|| io::Error::other("spill file offset overflow"))?;
        self.extents.push(Extent { off, len });
        Ok(())
    }
}

/// Append one `[key][len][record]` run entry to `out`.
pub(crate) fn push_run_entry(
    out: &mut Vec<u8>,
    (chrom, pos, index, is_r2): RunKey,
    rec: &[u8],
) -> io::Result<()> {
    out.push(chrom);
    out.extend_from_slice(&pos.to_le_bytes());
    out.extend_from_slice(&index.to_le_bytes());
    out.push(u8::from(is_r2));
    let len = u32::try_from(rec.len()).map_err(io::Error::other)?;
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(rec);
    Ok(())
}

/// One gzip member of the run entries `raw`, fast-compressed unless the first one (so, in key order,
/// every one) is unmapped: unmapped reads sort by input index, so the merge reads that part of the
/// runs one run after the other, and inflating it would keep one core busy and the others waiting.
pub(crate) fn gzip_member(raw: &[u8]) -> io::Result<Vec<u8>> {
    let unmapped = raw.first() == Some(&u8::MAX);
    let (cap, level) = if unmapped {
        (raw.len() + (raw.len() >> 8) + 64, Compression::none())
    } else {
        (raw.len() >> 1, Compression::fast())
    };
    let mut gz = GzEncoder::new(Vec::with_capacity(cap), level);
    gz.write_all(raw)?;
    gz.finish()
}

/// `<scratch_dir>/pulsar-sort.<pid>.<n>`, `<out>.pulsar-sort.<pid>.<n>`, or
/// `<temp dir>/pulsar-sort.<pid>.<n>` for a special output; `n` counts writers in this process.
fn spill_prefix(out: &Path, scratch_dir: Option<&Path>) -> PathBuf {
    static WRITERS: AtomicU64 = AtomicU64::new(0);
    let tag = format!(
        "pulsar-sort.{}.{}",
        std::process::id(),
        WRITERS.fetch_add(1, Ordering::Relaxed)
    );
    scratch_path_in(out, scratch_dir, &tag)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn non_file_outputs_spill_under_the_temp_dir_and_writers_never_share_a_name() {
        for special in ["/dev/null", "/dev/stdout", "/proc/self/fd/1"] {
            let p = spill_prefix(Path::new(special), None);
            assert!(p.starts_with(std::env::temp_dir()), "{special}");
        }
        let out = Path::new("/dev/shm/x.bam");
        assert!(spill_prefix(out, None).starts_with("/dev/shm"));
        assert_ne!(spill_prefix(out, None), spill_prefix(out, None));
        let custom = Path::new("/tmp/custom-scratch");
        assert!(spill_prefix(out, Some(custom)).starts_with(custom));
    }

    #[test]
    fn a_failed_background_run_is_reported_with_its_name() -> io::Result<()> {
        let mut runs = SpillRuns::new(Path::new("/dev/null"), None);
        runs.spill(true, |_| Err(io::Error::other("disk full")))?;
        let e = runs.wait().err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("run_0") && e.contains("disk full"), "{e}");
        Ok(())
    }

    #[test]
    fn extent_spill_uses_one_fd_and_honors_scratch_dir() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_spill_dir_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let mut runs = SpillRuns::new(Path::new("/dev/null"), Some(&dir));
        for k in 0..4u8 {
            let payload = vec![b'A' + k; 100 + usize::from(k) * 17];
            runs.spill(k % 2 == 0, move |w| w.write_all(&payload))?;
        }
        runs.wait()?;
        assert_eq!(runs.extents().len(), 4);
        let file = runs.file().ok_or_else(|| io::Error::other("no file"))?;
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::io::AsRawFd as _;
            let link = std::fs::read_link(format!("/proc/self/fd/{}", file.as_raw_fd()))?;
            assert!(
                link.to_string_lossy()
                    .contains(&dir.to_string_lossy().into_owned()),
                "spill fd must live in scratch_dir: {}",
                link.display()
            );
        }
        for (k, &ext) in runs.extents().iter().enumerate() {
            let mut got = Vec::new();
            ExtentReader::new(file, ext).read_to_end(&mut got)?;
            let want = vec![b'A' + u8::try_from(k).map_err(io::Error::other)?; 100 + k * 17];
            assert_eq!(got, want, "extent {k}");
        }
        drop(runs);
        std::fs::remove_dir_all(&dir)
    }

    #[test]
    fn truncated_extent_returns_unexpected_eof() -> io::Result<()> {
        let mut runs = SpillRuns::new(Path::new("/dev/null"), None);
        let m1 = gzip_member(b"member-one")?;
        let m2 = gzip_member(b"member-two")?;
        let m1_len = u64::try_from(m1.len()).map_err(io::Error::other)?;
        runs.spill(false, move |w| {
            w.write_all(&m1)?;
            w.write_all(&m2)
        })?;
        let file = runs.file().ok_or_else(|| io::Error::other("no file"))?;
        let ext = runs.extents()[0];
        // Truncate right on the gzip-member boundary so `read_at` hits 0 before `ext.end`.
        file.set_len(ext.off + m1_len)?;
        let mut got = Vec::new();
        let err = ExtentReader::new(file, ext)
            .read_to_end(&mut got)
            .err()
            .map(|e| e.kind());
        assert_eq!(err, Some(io::ErrorKind::UnexpectedEof));
        Ok(())
    }
}
