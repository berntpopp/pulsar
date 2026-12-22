//! The checksums of a PCRM container (layout: [`crate::cram`]).

use std::io::{self, ErrorKind, Read};

use flate2::Crc;

use crate::cram::CRAM_MAGIC;

/// Version 1.0: without checksums.
const CRAM_MAGIC_V1: [u8; 27] = *b"PCRM\x01\x00PULSAR_CRAM_CONTAINER";

/// Reads a container after its magic, checking the checksums of version 2.
pub(crate) struct CheckedReader<R> {
    inner: R,
    checked: bool,
    /// Of the bytes since the last checksum, and of the slices' checksums.
    part: Crc,
    slices: Crc,
}

impl<R: Read> Read for CheckedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.part.update(&buf[..n]);
        Ok(n)
    }
}

impl<R: Read> CheckedReader<R> {
    pub(crate) fn open(mut inner: R) -> io::Result<Self> {
        let mut magic = [0u8; CRAM_MAGIC.len()];
        inner.read_exact(&mut magic)?;
        if magic != CRAM_MAGIC && magic != CRAM_MAGIC_V1 {
            return Err(io::Error::new(ErrorKind::InvalidData, "bad PCRM header"));
        }
        Ok(Self {
            inner,
            checked: magic == CRAM_MAGIC,
            part: Crc::new(),
            slices: Crc::new(),
        })
    }

    /// Compare `got` with the checksum that comes next in the file; returns it.
    fn expect(&mut self, got: u32) -> io::Result<[u8; 4]> {
        let mut stored = got.to_le_bytes();
        if self.checked {
            self.inner.read_exact(&mut stored)?;
        }
        if stored != got.to_le_bytes() {
            let msg = "damaged PCRM (checksum mismatch)";
            return Err(io::Error::new(ErrorKind::InvalidData, msg));
        }
        Ok(stored)
    }

    pub(crate) fn check_part(&mut self) -> io::Result<[u8; 4]> {
        let got = std::mem::take(&mut self.part).sum();
        self.expect(got)
    }

    pub(crate) fn check_slice(&mut self) -> io::Result<()> {
        let sum = self.check_part()?;
        self.slices.update(&sum);
        Ok(())
    }

    /// After the terminator: the checksum over all slices, then the end of the file.
    pub(crate) fn check_end(&mut self) -> io::Result<()> {
        self.expect(self.slices.sum())?;
        if self.checked && self.inner.read(&mut [0u8])? != 0 {
            let msg = "damaged PCRM (data after its end)";
            return Err(io::Error::new(ErrorKind::InvalidData, msg));
        }
        Ok(())
    }
}

/// Append the CRC-32 of `part` to it.
pub(crate) fn push_crc(part: &mut Vec<u8>) {
    let mut crc = Crc::new();
    crc.update(part);
    part.extend_from_slice(&crc.sum().to_le_bytes());
}

/// The checksum that ends `part`.
pub(crate) fn crc_of(part: &[u8]) -> &[u8] {
    &part[part.len().saturating_sub(4)..]
}
