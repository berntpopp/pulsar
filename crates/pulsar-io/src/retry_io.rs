//! Retry transient `EAGAIN` (`WouldBlock`) on file I/O with bounded backoff: network filesystems
//! (cephfs) can return it on a regular-file write, which must not abort a 20-minute alignment.

use std::io::{self, Read, Write};
use std::time::Duration;

/// Attempts per call; the pauses before attempts 2..=10 sum to ~6.5 s (10 ms doubling, 2 s cap).
const TRIES: u32 = 10;

/// `inner` with every `read`/`write`/`flush` retried on `WouldBlock`; `Interrupted` is retried
/// by `read_exact`/`write_all` as usual, and any other error is returned unchanged.
#[derive(Debug)]
pub struct RetryIo<T> {
    inner: T,
    pause: fn(u32),
}

impl<T> RetryIo<T> {
    pub const fn new(inner: T) -> Self {
        Self {
            inner,
            pause: backoff,
        }
    }
}

fn backoff(attempt: u32) {
    std::thread::sleep(Duration::from_millis((10u64 << attempt.min(8)).min(2_000)));
}

fn retry<R>(pause: fn(u32), mut op: impl FnMut() -> io::Result<R>) -> io::Result<R> {
    let mut attempt = 0;
    loop {
        match op() {
            Err(e) if e.kind() == io::ErrorKind::WouldBlock && attempt + 1 < TRIES => {
                pause(attempt);
                attempt += 1;
            }
            res => return res,
        }
    }
}

impl<W: Write> Write for RetryIo<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        retry(self.pause, || self.inner.write(buf))
    }

    fn flush(&mut self) -> io::Result<()> {
        retry(self.pause, || self.inner.flush())
    }
}

impl<R: Read> Read for RetryIo<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        retry(self.pause, || self.inner.read(buf))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Accepts writes into `out` after failing the first `fail` attempts with `WouldBlock`.
    struct Flaky {
        out: Vec<u8>,
        fail: u32,
    }

    impl Write for Flaky {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.fail > 0 {
                self.fail -= 1;
                return Err(io::ErrorKind::WouldBlock.into());
            }
            let n = buf.len().min(7); // short writes too
            self.out.extend_from_slice(&buf[..n]);
            Ok(n)
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn flaky(fail: u32) -> RetryIo<Flaky> {
        RetryIo {
            inner: Flaky {
                out: Vec::new(),
                fail,
            },
            pause: |_| {},
        }
    }

    #[test]
    fn transient_would_block_is_retried_and_the_bytes_are_unchanged() -> io::Result<()> {
        let data: Vec<u8> = (0..=255).collect();
        let mut w = flaky(TRIES - 1);
        w.write_all(&data)?;
        w.flush()?;
        assert_eq!(w.inner.out, data);
        Ok(())
    }

    #[test]
    fn persistent_would_block_surfaces_after_bounded_tries() {
        let mut w = flaky(u32::MAX);
        let err = w.write_all(b"x").err().map(|e| e.kind());
        assert_eq!(err, Some(io::ErrorKind::WouldBlock));
        assert_eq!(w.inner.fail, u32::MAX - TRIES, "exactly TRIES attempts");
    }
}
