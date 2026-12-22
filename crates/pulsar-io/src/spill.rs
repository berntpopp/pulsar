//! Sorted runs of the external merge sorts (BAM, PCRM) on unlinked scratch files.
//!
//! A run is a concatenation of fast gzip members holding `[key][len][record]` entries in key order
//! (~3x smaller than raw). Its file is unlinked as soon as it is created, so a run never outlives
//! the process, however that ends (IO-11: a cancelled 30M-pair job left ~24 GB behind).

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError, sync_channel};
use std::time::Duration;

use flate2::Compression;
use flate2::write::GzEncoder;
use pulsar_core::index::rayon::{self, Yield};

use crate::partial_file::{create_unlinked, publish_target, with_path};
use crate::retry_io::RetryIo;

/// Records per output packing group, and groups encoded in parallel per write.
pub(crate) const GROUP: usize = 4_096;
pub(crate) const GROUPS_PER_WRITE: usize = 32;

/// `(chrom, start, global pair index, is_r2)`: the in-memory writers' sort key, made global.
pub(crate) type RunKey = (u8, u32, u64, bool);
pub(crate) type RunWriter = BufWriter<RetryIo<File>>;

/// The runs written so far, with at most one still being written by a Rayon task.
#[derive(Debug)]
pub(crate) struct SpillRuns {
    prefix: PathBuf,
    runs: Vec<File>,
    in_flight: Option<Receiver<io::Result<()>>>,
}

impl SpillRuns {
    pub(crate) fn new(out: &Path) -> Self {
        Self {
            prefix: spill_prefix(out),
            runs: Vec::new(),
            in_flight: None,
        }
    }

    pub(crate) fn runs(&self) -> &[File] {
        &self.runs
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
        let path = self.run_path(self.runs.len());
        let file = create_unlinked(&path)?;
        let mut w = BufWriter::with_capacity(4 << 20, RetryIo::new(file.try_clone()?));
        self.runs.push(file);
        let job = move || {
            write(&mut w)
                .and_then(|()| w.flush())
                .map_err(|e| with_path(&path, &e))
        };
        if !background {
            return job();
        }
        let (tx, rx) = sync_channel(1);
        rayon::spawn(move || drop(tx.send(job())));
        self.in_flight = Some(rx);
        Ok(())
    }

    /// Wait for the run being written; a worker thread runs other Rayon jobs meanwhile (the run's
    /// own task among them, so this cannot deadlock a 1-thread pool).
    pub(crate) fn wait(&mut self) -> io::Result<()> {
        let Some(rx) = self.in_flight.take() else {
            return Ok(());
        };
        loop {
            match rx.try_recv() {
                Ok(res) => return res,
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

/// One fast gzip member of `raw`.
pub(crate) fn gzip_member(raw: &[u8]) -> io::Result<Vec<u8>> {
    let mut gz = GzEncoder::new(Vec::with_capacity(raw.len() >> 1), Compression::fast());
    gz.write_all(raw)?;
    gz.finish()
}

/// `<out>.pulsar-sort.<pid>.<n>` (or `<temp dir>/pulsar-sort.<pid>.<n>` for a special output);
/// `n` counts writers in this process, so concurrent writers never share a name.
fn spill_prefix(out: &Path) -> PathBuf {
    static WRITERS: AtomicU64 = AtomicU64::new(0);
    let tag = format!(
        "pulsar-sort.{}.{}",
        std::process::id(),
        WRITERS.fetch_add(1, Ordering::Relaxed)
    );
    let Some(target) = publish_target(out) else {
        return std::env::temp_dir().join(tag);
    };
    let mut name = target.into_os_string();
    name.push(format!(".{tag}"));
    PathBuf::from(name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn non_file_outputs_spill_under_the_temp_dir_and_writers_never_share_a_name() {
        for special in ["/dev/null", "/dev/stdout", "/proc/self/fd/1"] {
            let p = spill_prefix(Path::new(special));
            assert!(p.starts_with(std::env::temp_dir()), "{special}");
        }
        let out = Path::new("/dev/shm/x.bam");
        assert!(spill_prefix(out).starts_with("/dev/shm"));
        assert_ne!(spill_prefix(out), spill_prefix(out));
    }

    #[test]
    fn a_failed_background_run_is_reported_with_its_name() -> io::Result<()> {
        let mut runs = SpillRuns::new(Path::new("/dev/null"));
        runs.spill(true, |_| Err(io::Error::other("disk full")))?;
        let e = runs.wait().err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("run_0") && e.contains("disk full"), "{e}");
        Ok(())
    }
}
