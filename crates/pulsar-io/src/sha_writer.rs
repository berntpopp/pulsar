//! A writer that SHA-256-hashes everything it writes on a helper thread, so a multi-GB output's
//! provenance digest costs no extra pass (and no wall time) after it is written.

use std::io::{self, Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Condvar, Mutex, OnceLock};
use std::thread::JoinHandle;
use std::time::Instant;

use sha2::{Digest, Sha256};

const SEND_AT: usize = 1 << 20;
const CHANNEL_DEPTH: usize = 32;
const READER_BUF_BYTES: usize = 262_144;

struct PreDigestBarrier {
    active: Mutex<usize>,
    cvar: Condvar,
}

static PRE_DIGESTS: OnceLock<PreDigestBarrier> = OnceLock::new();
static ACTIVE_PRE_DIGESTS: AtomicUsize = AtomicUsize::new(0);

fn pre_digest_barrier() -> &'static PreDigestBarrier {
    PRE_DIGESTS.get_or_init(|| PreDigestBarrier {
        active: Mutex::new(0),
        cvar: Condvar::new(),
    })
}

/// RAII guard registering a background input-digest job so [`Sha256Writer::new`] waits for it to
/// finish before spawning output-hashing and streaming I/O threads (prevents warm-cache thread spikes).
#[derive(Debug)]
pub struct PreDigestGuard(());

impl PreDigestGuard {
    /// Mark one background input-digest job as active until the returned guard is dropped.
    #[must_use]
    pub fn enter() -> Self {
        let b = pre_digest_barrier();
        if let Ok(mut n) = b.active.lock() {
            *n += 1;
            ACTIVE_PRE_DIGESTS.store(*n, Ordering::Release);
        }
        Self(())
    }
}

impl Drop for PreDigestGuard {
    fn drop(&mut self) {
        let b = pre_digest_barrier();
        if let Ok(mut n) = b.active.lock() {
            *n = n.saturating_sub(1);
            ACTIVE_PRE_DIGESTS.store(*n, Ordering::Release);
            if *n == 0 {
                b.cvar.notify_all();
            }
        }
    }
}

fn wait_for_pre_digests() {
    if ACTIVE_PRE_DIGESTS.load(Ordering::Acquire) == 0 {
        return;
    }
    let b = pre_digest_barrier();
    if let Ok(mut n) = b.active.lock() {
        while *n > 0 {
            match b.cvar.wait(n) {
                Ok(guard) => n = guard,
                Err(poisoned) => n = poisoned.into_inner(),
            }
        }
    }
}

fn digest_to_hex(digest: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(digest.len() * 2);
    for &b in digest {
        out.push(char::from(HEX[usize::from(b >> 4)]));
        out.push(char::from(HEX[usize::from(b & 0x0f)]));
    }
    out
}

/// Stream `reader` through hardware-accelerated SHA-256 and return `(lowercase_hex, bytes_read)`.
pub fn sha256_reader(mut reader: impl Read) -> io::Result<(String, u64)> {
    let (mut sha, mut buf, mut bytes) = (Sha256::new(), vec![0u8; READER_BUF_BYTES], 0u64);
    loop {
        match reader.read(&mut buf)? {
            0 => return Ok((digest_to_hex(&sha.finalize()), bytes)),
            n => {
                sha.update(&buf[..n]);
                bytes = bytes.saturating_add(n as u64);
            }
        }
    }
}

fn stage_timers_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| {
        std::env::var("PULSAR_STAGE_TIMERS").is_ok_and(|v| !v.is_empty() && v != "0")
    })
}

fn elapsed_ns(t: Instant) -> u64 {
    u64::try_from(t.elapsed().as_nanos()).unwrap_or(u64::MAX)
}

#[derive(Debug, Default)]
struct ShaTimer {
    enabled: bool,
    send_ns: u64,
    send_calls: u64,
    max_buf: usize,
}

impl ShaTimer {
    fn new() -> Self {
        Self {
            enabled: stage_timers_enabled(),
            ..Self::default()
        }
    }

    fn send(&mut self, tx: &SyncSender<Vec<u8>>, buf: Vec<u8>) -> io::Result<()> {
        if !self.enabled {
            return tx.send(buf).map_err(|_| hash_err());
        }
        self.max_buf = self.max_buf.max(buf.len());
        let t0 = Instant::now();
        let res = tx.send(buf).map_err(|_| hash_err());
        self.send_ns = self.send_ns.saturating_add(elapsed_ns(t0));
        self.send_calls += 1;
        res
    }

    #[expect(
        clippy::print_stderr,
        reason = "opt-in PULSAR_STAGE_TIMERS diagnostics go to stderr"
    )]
    #[allow(
        clippy::cast_precision_loss,
        reason = "diagnostic millisecond formatting"
    )]
    fn report(&self, bytes: u64, join_ns: u64) {
        if !self.enabled {
            return;
        }
        let ms = |ns: u64| ns as f64 / 1e6;
        let total_stall = self.send_ns.saturating_add(join_ns);
        eprintln!(
            "[stage-timer] sha_writer bytes={bytes} send_calls={} max_buf={} \
             send_ms={:.3} join_ms={:.3} total_stall_ms={:.3}",
            self.send_calls,
            self.max_buf,
            ms(self.send_ns),
            ms(join_ns),
            ms(total_stall),
        );
    }
}

#[derive(Debug)]
struct HasherState {
    tx: SyncSender<Vec<u8>>,
    ret_rx: Receiver<Vec<u8>>,
    hasher: JoinHandle<(String, u64)>,
    timer: ShaTimer,
}

/// `inner` plus a SHA-256 of every byte written through it (in order).
#[derive(Debug)]
pub struct Sha256Writer<W> {
    inner: W,
    buf: Vec<u8>,
    state: Box<HasherState>,
}

impl<W: Write> Sha256Writer<W> {
    /// Wrap `inner`; fails only if the hashing thread cannot be spawned.
    pub fn new(inner: W) -> io::Result<Self> {
        wait_for_pre_digests();
        let (tx, rx) = sync_channel::<Vec<u8>>(CHANNEL_DEPTH);
        let (ret_tx, ret_rx) = sync_channel::<Vec<u8>>(CHANNEL_DEPTH + 1);
        let hasher = std::thread::Builder::new()
            .name("pulsar-sha256".to_owned())
            .spawn(move || {
                let mut sha = Sha256::new();
                let mut bytes = 0u64;
                for mut b in rx {
                    sha.update(&b);
                    bytes = bytes.saturating_add(b.len() as u64);
                    b.clear();
                    // Non-blocking return prevents any cyclic wait with `tx.send`.
                    let _ = ret_tx.try_send(b);
                }
                (digest_to_hex(&sha.finalize()), bytes)
            })?;
        Ok(Self {
            inner,
            buf: Vec::with_capacity(SEND_AT),
            state: Box::new(HasherState {
                tx,
                ret_rx,
                hasher,
                timer: ShaTimer::new(),
            }),
        })
    }

    /// The flushed inner writer, the lowercase hex SHA-256 of all bytes written and their count.
    pub fn finish(mut self) -> io::Result<(W, String, u64)> {
        self.inner.flush()?;
        let Self { inner, buf, state } = self;
        let HasherState {
            tx,
            ret_rx: _,
            hasher,
            mut timer,
        } = *state;
        timer.send(&tx, buf)?;
        drop(tx);
        let t_join = timer.enabled.then(Instant::now);
        let (hex, bytes) = hasher.join().map_err(|_| hash_err())?;
        let join_ns = t_join.map_or(0, elapsed_ns);
        timer.report(bytes, join_ns);
        Ok((inner, hex, bytes))
    }
}

fn hash_err() -> io::Error {
    io::Error::other("SHA-256 output hashing thread stopped")
}

impl<W: Write> Write for Sha256Writer<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(data)?;
        let mut rem = &data[..n];
        while !rem.is_empty() {
            let take = rem.len().min(SEND_AT - self.buf.len());
            self.buf.extend_from_slice(&rem[..take]);
            rem = &rem[take..];
            if self.buf.len() == SEND_AT {
                let next = self
                    .state
                    .ret_rx
                    .try_recv()
                    .unwrap_or_else(|_| Vec::with_capacity(SEND_AT));
                let full = std::mem::replace(&mut self.buf, next);
                self.state.timer.send(&self.state.tx, full)?;
            }
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::config::sha256_hex;

    #[test]
    fn digest_matches_the_bytes_written_across_send_boundaries() -> io::Result<()> {
        let data: Vec<u8> = (0..3 * SEND_AT + 12_345)
            .map(|i| u8::try_from(i * 31 % 251).unwrap_or_default())
            .collect();
        let mut w = Sha256Writer::new(Vec::new())?;
        for piece in data.chunks(77_777) {
            w.write_all(piece)?;
        }
        let (inner, hex, bytes) = w.finish()?;
        assert_eq!((inner.len(), bytes), (data.len(), data.len() as u64));
        assert_eq!(hex, sha256_hex(&data));
        assert_eq!(inner, data);
        Ok(())
    }

    #[test]
    fn empty_output_hashes_to_the_empty_digest() -> io::Result<()> {
        let mut w = Sha256Writer::new(Vec::new())?;
        assert_eq!(w.write(&[])?, 0);
        let (inner, hex, bytes) = w.finish()?;
        assert_eq!((inner.len(), bytes), (0, 0));
        assert_eq!(hex, sha256_hex(&[]));
        Ok(())
    }

    /// Fails the first write with `WouldBlock`, then accepts at most 7 bytes per call.
    #[derive(Default)]
    struct Flaky {
        out: Vec<u8>,
        failed: bool,
        flushes: u32,
    }

    impl Write for Flaky {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if !self.failed {
                self.failed = true;
                return Err(io::ErrorKind::WouldBlock.into());
            }
            let n = buf.len().min(7);
            self.out.extend_from_slice(&buf[..n]);
            Ok(n)
        }

        fn flush(&mut self) -> io::Result<()> {
            self.flushes += 1;
            Ok(())
        }
    }

    #[test]
    fn failed_and_short_writes_hash_only_the_bytes_the_inner_writer_took() -> io::Result<()> {
        let data: Vec<u8> = (0..=255).collect();
        let mut w = Sha256Writer::new(Flaky::default())?;
        let err = w.write(&data).err().map(|e| e.kind());
        assert_eq!(err, Some(io::ErrorKind::WouldBlock));
        w.write_all(&data)?; // the caller's retry, split into 7-byte short writes
        w.flush()?;
        let (inner, hex, bytes) = w.finish()?;
        assert_eq!(
            inner.flushes, 2,
            "flush and finish both reach the inner writer"
        );
        assert_eq!(inner.out, data);
        assert_eq!((hex, bytes), (sha256_hex(&data), data.len() as u64));
        Ok(())
    }

    #[test]
    fn large_unaligned_writes_keep_buf_capacity_bounded() -> io::Result<()> {
        let data: Vec<u8> = (0..5 * SEND_AT + 19_999)
            .map(|i| u8::try_from((i * 131 + 17) % 251).unwrap_or_default())
            .collect();
        let mut w = Sha256Writer::new(Vec::new())?;
        // Mix a sub-chunk prefix, a multi-MiB single write, an exact SEND_AT write, and a tail.
        let splits = [13_579, 3 * SEND_AT + 777, SEND_AT, data.len()];
        let mut pos = 0;
        for end in splits {
            let end = end.min(data.len());
            if pos < end {
                let n = w.write(&data[pos..end])?;
                assert_eq!(n, end - pos);
                assert!(w.buf.capacity() <= SEND_AT);
                assert!(w.buf.len() < SEND_AT);
                pos = end;
            }
        }
        let (inner, hex, bytes) = w.finish()?;
        assert_eq!((inner.len(), bytes), (data.len(), data.len() as u64));
        assert_eq!(hex, sha256_hex(&data));
        assert_eq!(inner, data);
        Ok(())
    }

    #[test]
    fn single_3gib_write_keeps_buf_bounded_and_matches_one_shot_sha256() -> io::Result<()> {
        const THREE_GIB: usize = 3 << 30;
        // Zero-initialized allocation stays demand-paged on Linux (minimal physical RSS).
        let data = vec![0u8; THREE_GIB];
        let mut w = Sha256Writer::new(io::sink())?;
        let n = w.write(&data)?;
        assert_eq!(n, THREE_GIB);
        assert!(
            w.buf.capacity() <= SEND_AT,
            "buf capacity {} exceeded SEND_AT ({SEND_AT})",
            w.buf.capacity()
        );
        assert!(w.buf.len() < SEND_AT);
        let (_sink, hex, bytes) = w.finish()?;
        assert_eq!(bytes, THREE_GIB as u64);
        assert_eq!(hex, sha256_hex(&data));
        Ok(())
    }

    #[test]
    fn sha256_writer_waits_for_active_pre_digest_guard() -> io::Result<()> {
        use std::sync::Arc;
        use std::sync::atomic::AtomicBool;
        use std::time::Duration;

        let guard = PreDigestGuard::enter();
        let started = Arc::new(AtomicBool::new(false));
        let started_bg = Arc::clone(&started);
        let h = std::thread::spawn(move || -> io::Result<()> {
            let w = Sha256Writer::new(Vec::new())?;
            started_bg.store(true, Ordering::Release);
            let _ = w.finish()?;
            Ok(())
        });
        std::thread::sleep(Duration::from_millis(25));
        assert!(
            !started.load(Ordering::Acquire),
            "Sha256Writer::new must wait while PreDigestGuard is active"
        );
        drop(guard);
        h.join().map_err(|_| io::Error::other("join failed"))??;
        assert!(started.load(Ordering::Acquire));
        Ok(())
    }
}
