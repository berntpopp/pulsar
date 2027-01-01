//! Write an output to `<out>.partial` and publish it under `<out>` only when it is complete, so a
//! failed or killed run never leaves a complete-looking file behind.

use std::fs::{File, Metadata, Permissions, TryLockError};
use std::io::{self, BufWriter, Seek as _, Write};
use std::os::unix::ffi::OsStrExt as _;
use std::os::unix::fs::{MetadataExt as _, OpenOptionsExt as _, PermissionsExt as _, fchown};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;

use crate::path_guard::resolve;
use crate::retry_io::{RetryIo, write_file};
use crate::sha_writer::Sha256Writer;
use crate::signal_cleanup;

/// `<out>.partial`; removed on drop unless `commit` published it as `target`.
///
/// It is locked (`flock`) while it is owned, so two runs with the same output cannot write into
/// one file; the partial of a killed run is unlocked and is replaced by the next run's.
///
/// A target that exists keeps its owner, group and permissions as far as this user may set them,
/// and the partial is never open to anyone who could not read the target. Access lists are not kept.
#[derive(Debug)]
pub struct PartialFile {
    partial: PathBuf,
    target: PathBuf,
    /// Holds the lock until the file is renamed or removed.
    lock: File,
    /// The open, locked target if it is a mount point, which cannot be renamed over.
    mounted: Option<File>,
    /// Drop leaves `partial` alone: it was renamed away (and may be the next run's by now), or it
    /// holds a finished result that could not be published.
    keep: bool,
    /// Slot in [`signal_cleanup`] so `SIGINT`/`SIGTERM` removes `partial` while it is owned.
    signal_slot: Option<usize>,
}

impl PartialFile {
    /// Create and lock `<out>.partial`, empty. `None` for a special output (`/dev/stdout`, a pipe,
    /// ...), which is written in place.
    ///
    /// # Errors
    /// If the file cannot be created or another run is writing it.
    pub fn for_output(out: &Path) -> io::Result<Option<Self>> {
        let Some(target) = publish_target(out) else {
            return Ok(None);
        };
        let mounted = is_mount_point(&target)
            .then(|| open_mounted(&target))
            .transpose()?;
        let mut name = target.as_os_str().to_owned();
        name.push(".partial");
        let partial = PathBuf::from(name);
        let old = old_file(&target);
        let lock = create_locked(&partial, old.is_some()).map_err(|e| with_path(&partial, &e))?;
        if let Some(old) = old {
            copy_access(&lock, &old, true);
        }
        let signal_slot = signal_cleanup::register(&partial);
        Ok(Some(Self {
            partial,
            target,
            lock,
            mounted,
            keep: false,
            signal_slot,
        }))
    }

    /// The path to write to.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.partial
    }

    /// Publish the finished (flushed and closed) file as its target: by a rename, or by copying it
    /// into a target that is a mount point (a bind-mounted file).
    ///
    /// # Errors
    /// If that fails; the finished file then stays at [`PartialFile::path`], which the message names.
    pub fn commit(mut self) -> io::Result<()> {
        self.publish()
    }

    fn publish(&mut self) -> io::Result<()> {
        if !is_same_file(&self.partial, &self.lock) {
            self.disarm_signal();
            self.keep = true; // not ours
            let e = io::Error::other("removed or replaced by another process during the run");
            return Err(with_path(&self.partial, &e));
        }
        self.disarm_signal();
        self.keep = true;
        match self.place() {
            Ok(renamed) => {
                self.keep = renamed;
                Ok(())
            }
            Err(e) => {
                let (to, at) = (self.target.display(), self.partial.display());
                let msg = format!("cannot write {to}: {e}; the finished output is kept as {at}");
                Err(io::Error::new(e.kind(), msg))
            }
        }
    }

    /// `true`: renamed; `false`: copied, so the partial can go.
    fn place(&mut self) -> io::Result<bool> {
        if self.mounted.is_none() {
            if let Some(old) = old_file(&self.target) {
                copy_access(&self.lock, &old, false); // it may have changed during the run
            }
            match std::fs::rename(&self.partial, &self.target) {
                // Mounted since the run started, or no /proc to tell.
                Err(e) if e.kind() == io::ErrorKind::ResourceBusy => {}
                res => return res.map(|()| true),
            }
        }
        let target = (self.mounted.take()).map_or_else(|| open_mounted(&self.target), Ok)?;
        let mut from = &self.lock;
        from.rewind()?;
        target.set_len(0)?;
        let mut to = BufWriter::with_capacity(4 << 20, RetryIo::new(&target));
        io::copy(&mut RetryIo::new(from), &mut to)?;
        to.flush()?;
        target.sync_all()?; // the partial is removed next
        Ok(false)
    }
    fn disarm_signal(&mut self) {
        if let Some(slot) = self.signal_slot.take() {
            signal_cleanup::unregister(slot);
        }
    }
}

impl Drop for PartialFile {
    fn drop(&mut self) {
        self.disarm_signal();
        if !self.keep {
            let _ = std::fs::remove_file(&self.partial); // best effort
        }
    }
}

/// The regular file that `target` names now.
fn old_file(target: &Path) -> Option<Metadata> {
    let old = std::fs::symlink_metadata(target).ok()?;
    old.is_file().then_some(old)
}

/// Give `f` the owner, group and permissions of `old`, or stricter ones where the owner or group
/// cannot be set. The owner may write while the run is `writing`, also if `old` is read-only.
/// Best effort: a file for which nothing can be set stays private, as [`create_locked`] made it.
fn copy_access(f: &File, old: &Metadata, writing: bool) {
    let mut mode = old.mode() & 0o777;
    let Ok(now) = f.metadata() else { return };
    if now.uid() != old.uid() {
        let _ = fchown(f, Some(old.uid()), None); // for root only
    }
    if now.gid() != old.gid() && fchown(f, None, Some(old.gid())).is_err() {
        // Members of the old group count as others now, and those of another one as the group:
        // both get only what the group and the others had in common.
        let both = (mode >> 3) & mode & 0o7;
        mode = (mode & 0o700) | (both << 3) | both;
    }
    if writing {
        mode |= 0o200;
    }
    let _ = f.set_permissions(Permissions::from_mode(mode));
}

/// Create and lock `path`, readable by its owner only if `private`. The unlocked file of a killed
/// run is replaced, not reused: it may be open to others. Filesystems without `flock` go unlocked.
fn create_locked(path: &Path, private: bool) -> io::Result<File> {
    // Another process can lock, rename or remove the file between our calls: retry then.
    for _ in 0..16 {
        let mut new = File::options();
        new.read(true).write(true).create_new(true);
        new.mode(if private { 0o600 } else { 0o666 });
        let (f, stale) = match new.open(path) {
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {
                match File::options().write(true).open(path) {
                    Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
                    f => (f?, true),
                }
            }
            f => (f?, false),
        };
        if matches!(f.try_lock(), Err(TryLockError::WouldBlock)) {
            break;
        }
        if is_same_file(path, &f) {
            if !stale {
                return Ok(f);
            }
            std::fs::remove_file(path)?;
        }
    }
    Err(busy())
}

fn busy() -> io::Error {
    io::Error::new(
        io::ErrorKind::ResourceBusy,
        "locked: another run is writing this output",
    )
}

fn is_same_file(path: &Path, f: &File) -> bool {
    let id = |m: Metadata| (m.dev(), m.ino());
    let (named, open) = (std::fs::metadata(path).map(id), f.metadata().map(id));
    named.is_ok_and(|n| open.is_ok_and(|o| n == o))
}

/// Open and lock a mounted target for writing; its content stays until the new one is complete.
fn open_mounted(target: &Path) -> io::Result<File> {
    let open = || {
        let f = File::options().write(true).open(target)?;
        match f.try_lock() {
            Err(TryLockError::WouldBlock) => Err(busy()),
            _ => Ok(f),
        }
    };
    open().map_err(|e| with_path(target, &e))
}

/// `path` is a mount point itself, such as a file bind-mounted into a container.
fn is_mount_point(path: &Path) -> bool {
    let (Ok(path), Ok(mounts)) = (
        std::fs::canonicalize(path),
        std::fs::read("/proc/self/mountinfo"),
    ) else {
        return false;
    };
    let mut name = Vec::new(); // the kernel writes blanks and backslashes in octal
    for &b in path.as_os_str().as_bytes() {
        match b {
            b' ' | b'\t' | b'\n' | b'\\' => name.extend(format!("\\{b:03o}").bytes()),
            _ => name.push(b),
        }
    }
    let mut lines = mounts.split(|&b| b == b'\n');
    lines.any(|l| l.split(|&b| b == b' ').nth(4) == Some(&name[..]))
}

/// A buffered output file that appears under its name only when [`OutputFile::finish`] succeeds;
/// a special output (`/dev/stdout`, a pipe, ...) is written in place.
#[derive(Debug)]
pub struct OutputFile {
    w: Out,
    partial: Option<PartialFile>, // dropped after `w`, which flushes into it
}

#[derive(Debug)]
enum Out {
    Plain(BufWriter<RetryIo<File>>),
    Hashed(Sha256Writer<BufWriter<RetryIo<File>>>),
}

impl OutputFile {
    /// Create `<out>.partial` (or open a special `out`). With `hash`, a regular file's SHA-256 is
    /// computed as it is written, so its provenance needs no second read.
    ///
    /// # Errors
    /// If the file cannot be created or another run is writing it.
    pub fn create(out: &Path, hash: bool) -> io::Result<Self> {
        let partial = PartialFile::for_output(out)?;
        let f = File::create(partial.as_ref().map_or(out, PartialFile::path))?;
        let w = BufWriter::with_capacity(4 << 20, RetryIo::new(f));
        let w = if hash && partial.is_some() {
            Out::Hashed(Sha256Writer::new(w)?)
        } else {
            Out::Plain(w)
        };
        Ok(Self { w, partial })
    }

    /// Flush, close and publish the file; returns its SHA-256 (hex) and size if it was hashed.
    ///
    /// # Errors
    /// If the last bytes cannot be written or the file cannot be renamed.
    pub fn finish(self) -> io::Result<Option<(String, u64)>> {
        let digest = match self.w {
            Out::Plain(mut w) => w.flush().map(|()| None)?, // `w` closes here
            Out::Hashed(w) => {
                let (file, sha, bytes) = w.finish()?;
                drop(file); // closed before the rename
                Some((sha, bytes))
            }
        };
        self.partial.map_or(Ok(()), PartialFile::commit)?;
        Ok(digest)
    }
}

impl Write for OutputFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.w {
            Out::Plain(w) => w.write(buf),
            Out::Hashed(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.w {
            Out::Plain(w) => w.flush(),
            Out::Hashed(w) => w.flush(),
        }
    }
}

/// [`write_output`] for a text produced in pieces: published only by [`TextOutput::finish`], and
/// gzip-compressed for a `.gz` name.
#[derive(Debug)]
pub enum TextOutput {
    Plain(OutputFile),
    Gzip(Box<GzEncoder<OutputFile>>),
}

impl TextOutput {
    /// # Errors
    /// See [`OutputFile::create`].
    pub fn create(out: &Path) -> io::Result<Self> {
        let f = OutputFile::create(out, false)?;
        Ok(if has_gz_name(out) {
            Self::Gzip(Box::new(GzEncoder::new(f, Compression::fast())))
        } else {
            Self::Plain(f)
        })
    }

    /// Complete, close and publish the file.
    ///
    /// # Errors
    /// See [`OutputFile::finish`].
    pub fn finish(self) -> io::Result<()> {
        let f = match self {
            Self::Plain(f) => f,
            Self::Gzip(enc) => enc.finish()?,
        };
        f.finish().map(drop)
    }
}

impl Write for TextOutput {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
        }
    }
}

fn has_gz_name(out: &Path) -> bool {
    out.extension().is_some_and(|e| e == "gz")
}

/// Write `contents` to `out` through `<out>.partial` (in place for a special output), retrying
/// transient `WouldBlock` (`EAGAIN`) errors on network filesystems. A `.gz` name gets gzip.
pub fn write_output(out: &Path, contents: impl AsRef<[u8]>) -> io::Result<()> {
    let gz;
    let mut contents = contents.as_ref();
    if has_gz_name(out) {
        let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(contents)?;
        gz = enc.finish()?;
        contents = &gz;
    }
    let Some(p) = PartialFile::for_output(out)? else {
        return write_file(out, contents);
    };
    write_file(p.path(), contents)?;
    p.commit()
}

/// Empty the regular file `out`, if there is one. It is replaced like any output, so its links and
/// permissions survive, other hard links to the old content keep it, and a full disk does not matter.
///
/// # Errors
/// See [`OutputFile::create`].
pub fn empty_existing(out: &Path) -> io::Result<()> {
    if out.is_file() {
        write_output(out, "")?;
    }
    Ok(())
}

/// A new private read-write scratch file at `path`, already unlinked: the open handle keeps the
/// data and the kernel frees it however the process ends (error, `SIGKILL`, ...).
pub fn create_unlinked(path: &Path) -> io::Result<File> {
    let open = || {
        let mut new = File::options();
        let f = new.read(true).write(true).create_new(true).mode(0o600);
        let f = f.open(path)?;
        std::fs::remove_file(path)?;
        Ok(f)
    };
    open().map_err(|e| with_path(path, &e))
}

/// The name of a scratch file for `out`: `<out>.<tag>` on the filesystem of the output, or
/// `<temp dir>/<tag>` for a special output.
#[must_use]
pub fn scratch_path(out: &Path, tag: &str) -> PathBuf {
    scratch_path_in(out, None, tag)
}

/// The name of a scratch file for `out`: `<scratch_dir>/<tag>` when `scratch_dir` is set,
/// otherwise `<out>.<tag>` on the filesystem of the output (or `<temp dir>/<tag>` for a special
/// output).
#[must_use]
pub fn scratch_path_in(out: &Path, scratch_dir: Option<&Path>, tag: &str) -> PathBuf {
    if let Some(dir) = scratch_dir {
        return dir.join(tag);
    }
    let Some(target) = publish_target(out) else {
        return std::env::temp_dir().join(tag);
    };
    let mut name = target.into_os_string();
    name.push(format!(".{tag}"));
    PathBuf::from(name)
}

/// `e` with `path` in its message.
pub(crate) fn with_path(path: &Path, e: &io::Error) -> io::Error {
    io::Error::new(e.kind(), format!("{}: {e}", path.display()))
}

/// The file to publish `out` as: `out` itself, or what it links to for a symlink to a regular
/// file or to nothing yet (so the link survives, and its target appears only when it is complete).
/// `None` for a special output.
fn publish_target(out: &Path) -> Option<PathBuf> {
    if !is_special_file(out) {
        return Some(out.to_path_buf());
    }
    let is_link = std::fs::symlink_metadata(out).is_ok_and(|m| m.is_symlink());
    if !is_link || is_device_path(out) {
        return None;
    }
    let target = match std::fs::metadata(out) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => resolve(out),
        _ => std::fs::canonicalize(out).ok()?,
    };
    (!is_special_file(&target)).then_some(target)
}

/// A name for a device or an open stream (`/dev/stdout`, `/dev/fd/3`, `/proc/self/fd/3`), not for a
/// file of its own. Names under `/dev/shm` (a tmpfs) and `/proc/<pid>/cwd` or `root` are ordinary.
#[must_use]
pub fn is_device_path(p: &Path) -> bool {
    let in_proc = p.starts_with("/proc")
        && !(p.components()).any(|c| c.as_os_str() == "cwd" || c.as_os_str() == "root");
    in_proc || (p.starts_with("/dev") && !p.starts_with("/dev/shm"))
}

/// `/dev/*`, `/proc/*` or an existing path that is not itself a regular file (a symlink such as
/// `/dev/stdout` redirected to a file, a FIFO, a device): never renamed over.
#[must_use]
pub fn is_special_file(out: &Path) -> bool {
    is_device_path(out) || std::fs::symlink_metadata(out).is_ok_and(|m| !m.is_file())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read as _;

    fn open(out: &Path) -> io::Result<PartialFile> {
        PartialFile::for_output(out)?.ok_or_else(|| io::Error::other("special"))
    }

    #[test]
    fn commit_publishes_and_drop_removes() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-partial-{}.sam", std::process::id()));
        let p = open(&out)?;
        std::fs::write(p.path(), b"x")?;
        let partial = p.path().to_path_buf();
        drop(p);
        assert!(
            !partial.exists() && !out.exists(),
            "an uncommitted output is removed"
        );
        let p = open(&out)?;
        std::fs::write(p.path(), b"x")?;
        p.commit()?;
        assert!(
            out.exists() && !partial.exists(),
            "commit renames to the target"
        );
        std::fs::remove_file(&out)?;
        write_output(&out, b"y")?;
        assert!(std::fs::read(&out)? == b"y" && !partial.exists());
        std::fs::remove_file(&out)?;
        assert!(PartialFile::for_output(Path::new("/dev/stdout"))?.is_none());
        Ok(())
    }

    /// IO-14: two runs with one `-o` used to share `<out>.partial` and publish a mixed file.
    #[test]
    fn a_second_writer_is_refused_and_a_killed_runs_partial_is_taken_over() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-lock-{}.sam", std::process::id()));
        let mut first = OutputFile::create(&out, true)?;
        let second = OutputFile::create(&out, true).map(drop);
        let msg = second.err().map(|e| e.to_string()).unwrap_or_default();
        assert!(msg.contains("another run is writing"), "{msg}");
        first.write_all(b"first")?;
        let sha = pulsar_core::config::sha256_hex(b"first");
        assert_eq!(first.finish()?, Some((sha, 5)));
        assert_eq!(std::fs::read(&out)?, b"first");
        let partial = PathBuf::from(format!("{}.partial", out.display()));
        std::fs::write(&partial, b"left by a killed run")?;
        let mut next = OutputFile::create(&out, false)?;
        next.write_all(b"next")?;
        assert_eq!(std::fs::read(&out)?, b"first", "old output kept until done");
        assert_eq!(next.finish()?, None);
        assert_eq!(std::fs::read(&out)?, b"next");
        assert!(!partial.exists());
        // Through a symlink: the link stays, its target is replaced only by a finished file.
        let link = PathBuf::from(format!("{}.link", out.display()));
        std::os::unix::fs::symlink(&out, &link)?;
        let mut w = OutputFile::create(&link, false)?;
        w.write_all(b"half")?;
        w.flush()?;
        drop(w);
        assert_eq!(
            std::fs::read(&out)?,
            b"next",
            "a failed run changes nothing"
        );
        write_output(&link, b"via link")?;
        assert!(std::fs::symlink_metadata(&link)?.is_symlink());
        assert_eq!(std::fs::read(&out)?, b"via link");
        std::fs::remove_file(&link)?;
        std::fs::remove_file(&out)
    }

    /// IO-N1: the partial that exists once a run has published its output is the next run's.
    #[test]
    fn a_published_output_never_removes_the_next_runs_partial() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-next-{}.sam", std::process::id()));
        let mut first = open(&out)?;
        std::fs::write(first.path(), b"first")?;
        first.publish()?;
        let next = open(&out)?; // before `first` is dropped
        std::fs::write(next.path(), b"next")?;
        drop(first);
        next.commit()?;
        assert_eq!(std::fs::read(&out)?, b"next");
        // A partial that is no longer ours is neither published nor removed.
        let mine = open(&out)?;
        std::fs::remove_file(mine.path())?;
        std::fs::write(mine.path(), b"other")?;
        let partial = mine.path().to_path_buf();
        assert!(mine.commit().is_err());
        assert_eq!(std::fs::read(&out)?, b"next");
        assert_eq!(std::fs::read(&partial)?, b"other");
        std::fs::remove_file(&partial)?;
        std::fs::remove_file(&out)
    }

    /// IO-R1: also while it is written, and if the permissions change during the run.
    #[test]
    fn a_partial_is_never_more_readable_than_its_target() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-mode-{}.sam", std::process::id()));
        std::fs::write(&out, b"old")?;
        let chmod = |p: &Path, m| std::fs::set_permissions(p, Permissions::from_mode(m));
        let mode = |p: &Path| std::fs::metadata(p).map(|m| m.mode() & 0o777);
        for (target, writing) in [
            (0o600, 0o600),
            (0o640, 0o640),
            (0o400, 0o600),
            (0o666, 0o666),
        ] {
            chmod(&out, target)?;
            let p = open(&out)?;
            assert_eq!(mode(p.path())?, writing);
            p.commit()?;
            assert_eq!(mode(&out)?, target);
        }
        let p = open(&out)?;
        chmod(&out, 0o600)?;
        p.commit()?;
        assert_eq!(mode(&out)?, 0o600);
        std::fs::remove_file(&out)
    }

    /// The finished output of a run is never deleted because it cannot be published.
    #[test]
    fn an_output_that_cannot_be_published_is_kept_as_the_partial() -> io::Result<()> {
        let out = std::env::temp_dir().join(format!("pulsar-kept-{}.sam", std::process::id()));
        let p = open(&out)?;
        std::fs::write(p.path(), b"result")?;
        let partial = p.path().to_path_buf();
        std::fs::create_dir(&out)?;
        let e = p.commit().err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains(&format!("kept as {}", partial.display())), "{e}");
        assert_eq!(std::fs::read(&partial)?, b"result");
        std::fs::remove_file(&partial)?;
        std::fs::remove_dir(&out)
    }

    #[test]
    fn device_paths_are_streams_not_files_under_proc_or_dev_shm() {
        for p in ["/dev/stdout", "/dev/fd/3", "/proc/self/fd/3", "/dev/null"] {
            assert!(is_device_path(Path::new(p)), "{p}");
        }
        for p in ["/dev/shm/x", "/proc/self/cwd/x", "/proc/7/root/x", "dev/x"] {
            assert!(!is_device_path(Path::new(p)), "{p}");
        }
    }

    #[test]
    fn gz_outputs_are_gzip_and_scratch_files_leave_no_name() -> io::Result<()> {
        let pid = std::process::id();
        let out = std::env::temp_dir().join(format!("pulsar-gz-{pid}.tsv.gz"));
        write_output(&out, "a\tb\n")?;
        let mut text = String::new();
        flate2::read::GzDecoder::new(File::open(&out)?).read_to_string(&mut text)?;
        std::fs::remove_file(&out)?;
        assert_eq!(text, "a\tb\n");
        let p = std::env::temp_dir().join(format!("pulsar-scratch-{pid}"));
        let mut f = create_unlinked(&p)?;
        f.write_all(b"z")?;
        assert!(!p.exists());
        assert_eq!(
            scratch_path_in(Path::new("/a/b.bam"), Some(Path::new("/tmp/s")), "tag"),
            PathBuf::from("/tmp/s/tag")
        );
        Ok(())
    }
}
