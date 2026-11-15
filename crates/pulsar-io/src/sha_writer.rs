//! A writer that SHA-256-hashes everything it writes on a helper thread, so a multi-GB output's
//! provenance digest costs no extra pass (and no wall time) after it is written.

use std::io::{self, Write};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::thread::JoinHandle;

use pulsar_core::config::Sha256;

const SEND_AT: usize = 1 << 20;

/// `inner` plus a SHA-256 of every byte written through it (in order).
#[derive(Debug)]
pub struct Sha256Writer<W> {
    inner: W,
    buf: Vec<u8>,
    tx: SyncSender<Vec<u8>>,
    hasher: JoinHandle<Sha256>,
}

impl<W: Write> Sha256Writer<W> {
    /// Wrap `inner`; fails only if the hashing thread cannot be spawned.
    pub fn new(inner: W) -> io::Result<Self> {
        let (tx, rx) = sync_channel::<Vec<u8>>(4);
        let hasher = std::thread::Builder::new().spawn(move || {
            let mut sha = Sha256::default();
            for b in rx {
                sha.update(&b);
            }
            sha
        })?;
        Ok(Self {
            inner,
            buf: Vec::with_capacity(SEND_AT),
            tx,
            hasher,
        })
    }

    /// The flushed inner writer, the lowercase hex SHA-256 of all bytes written and their count.
    pub fn finish(mut self) -> io::Result<(W, String, u64)> {
        self.inner.flush()?;
        let Self {
            inner,
            buf,
            tx,
            hasher,
        } = self;
        tx.send(buf).map_err(|_| hash_err())?;
        drop(tx);
        let (hex, bytes) = hasher.join().map_err(|_| hash_err())?.finish();
        Ok((inner, hex, bytes))
    }
}

fn hash_err() -> io::Error {
    io::Error::other("SHA-256 output hashing thread stopped")
}

impl<W: Write> Write for Sha256Writer<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(data)?;
        self.buf.extend_from_slice(&data[..n]);
        if self.buf.len() >= SEND_AT {
            let full = std::mem::replace(&mut self.buf, Vec::with_capacity(SEND_AT));
            self.tx.send(full).map_err(|_| hash_err())?;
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
}
