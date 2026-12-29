//! Bounded-memory coordinate-sorted PCRM writer: the external merge sort of [`crate::bam_sort`] for
//! the container of [`crate::cram`].
//!
//! Each pair is encoded once, when it is pushed, into a self-contained record; only the read-name
//! and position deltas depend on the neighbours in the final order, and they are formed when a
//! 4,096-pair slice is assembled. Full buffers spill as sorted runs, so memory is bounded by
//! `spill_pairs` and the file is byte-identical to one written from a single in-memory batch.

use std::io::{self, Write};
use std::path::Path;

use flate2::Crc;
use pulsar_core::index::rayon::prelude::*;

use crate::bam_merge::merge_runs;
use crate::bam_min::MatePair;
use crate::cram::{
    CRAM_MAGIC, ColumnarStreams, encode_mate_coord_flag, encode_mate_spans_cigar,
    encode_qname_delta, encode_read_diff, mate_coord, write_deflate_stream,
};
use crate::cram_check::{crc_of, push_crc};
use crate::fasta::ContigView;
use crate::fastq::FastqPair;
use crate::ga4gh::format_sam_header_with_rg_and_cl;
use crate::partial_file::OutputFile;
use crate::spill::{
    GROUP, GROUPS_PER_WRITE, RunKey, RunWriter, SpillRuns, gzip_member, push_run_entry,
};

/// Pairs encoded per parallel task of `push`.
const ENCODE_CHUNK: usize = 512;

/// Coordinate-sorted PCRM writer whose memory is bounded by `spill_pairs`, not by input size.
#[derive(Debug)]
pub struct SortingPcrmWriter {
    out: OutputFile,
    spill_pairs: usize,
    buf: RecordBuf,
    next_index: u64,
    spill: SpillRuns,
}

/// Encoded pair records, back to back, with each one's sort key and byte range.
#[derive(Debug, Default)]
struct RecordBuf {
    bytes: Vec<u8>,
    recs: Vec<(RunKey, usize, usize)>,
}

impl RecordBuf {
    fn append(&mut self, other: &Self) {
        let at = self.bytes.len();
        self.bytes.extend_from_slice(&other.bytes);
        let moved = other.recs.iter().map(|&(k, s, e)| (k, s + at, e + at));
        self.recs.extend(moved);
    }

    /// Keys are unique (they hold the pair index), so the unstable sort is deterministic.
    fn sort(&mut self) {
        self.recs.par_sort_unstable_by_key(|r| r.0);
    }

    fn get(&self, &(_, start, end): &(RunKey, usize, usize)) -> &[u8] {
        &self.bytes[start..end]
    }
}

impl SortingPcrmWriter {
    /// Create `<path>.partial` (or `path` itself for `/dev/stdout`, a pipe, ...) and write the
    /// preamble and `SO:coordinate` header with optional `(@RG, @PG)` lines.
    ///
    /// # Errors
    /// If the file cannot be created or written.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_pairs: usize,
    ) -> io::Result<Self> {
        Self::create_with_scratch(path, contigs, rg_and_cl, spill_pairs, None)
    }

    /// Like [`Self::create`], routing unlinked sort spill files into `scratch_dir` when set.
    ///
    /// # Errors
    /// If the file cannot be created or written.
    pub fn create_with_scratch<C: ContigView>(
        path: &Path,
        contigs: &[C],
        (rg, cl): (Option<&str>, Option<&str>),
        spill_pairs: usize,
        scratch_dir: Option<&Path>,
    ) -> io::Result<Self> {
        let mut out = OutputFile::create(path, true)?;
        out.write_all(&CRAM_MAGIC)?;
        let hdr = format_sam_header_with_rg_and_cl(contigs, env!("CARGO_PKG_VERSION"), rg, cl)
            .replace("@HD\tVN:1.6\tSO:unsorted", "@HD\tVN:1.6\tSO:coordinate");
        let mut header = Vec::new();
        write_deflate_stream(&mut header, hdr.as_bytes())?;
        push_crc(&mut header);
        out.write_all(&header)?;
        Ok(Self {
            out,
            spill_pairs: spill_pairs.max(1),
            buf: RecordBuf::default(),
            next_index: 0,
            spill: SpillRuns::new(path, scratch_dir),
        })
    }

    /// Encode `pairs` with their `mates` into the buffer, spilling a sorted run when it is full.
    ///
    /// # Errors
    /// For a mate `> 192 bp`, batches of different length, or a failed spill.
    pub fn push<C: ContigView>(
        &mut self,
        contigs: &[C],
        pairs: &[FastqPair],
        mates: &[MatePair],
    ) -> io::Result<()> {
        let invalid = |m: &str| Err(io::Error::new(io::ErrorKind::InvalidInput, m));
        if pairs.len() != mates.len() {
            return invalid("PCRM batch: pairs and mates differ in length");
        }
        if pairs.iter().any(|p| p.long_seqs.is_some()) {
            return invalid(
                "PCRM/CRAM output supports reads <= 192 bp only; use --out-bam or --out-sam for longer reads",
            );
        }
        let base = self.next_index;
        let parts: Vec<RecordBuf> = pairs
            .par_chunks(ENCODE_CHUNK)
            .zip(mates.par_chunks(ENCODE_CHUNK))
            .enumerate()
            .map(|(k, (p, m))| encode_records(contigs, p, m, base + (k * ENCODE_CHUNK) as u64))
            .collect::<io::Result<_>>()?;
        for p in &parts {
            self.buf.append(p);
        }
        self.next_index += pairs.len() as u64;
        if self.buf.recs.len() >= self.spill_pairs {
            self.spill_run(true)?;
        }
        Ok(())
    }

    /// Write every slice in coordinate order plus the end sentinel and publish the file; returns
    /// its SHA-256 (hex) and size, hashed as it was written (`None` for a special output).
    ///
    /// # Errors
    /// If a run cannot be written or read back, or the output cannot be written.
    pub fn finish(mut self) -> io::Result<Option<(String, u64)>> {
        let mut slices_crc = Crc::new();
        if self.spill.is_empty() {
            self.buf.sort();
            let buf = &self.buf;
            for sup in buf.recs.chunks(GROUP * GROUPS_PER_WRITE) {
                let slices: Vec<Vec<u8>> = sup
                    .par_chunks(GROUP)
                    .map(|c| encode_slice(c.iter().map(|r| buf.get(r))))
                    .collect::<io::Result<_>>()?;
                for b in &slices {
                    slices_crc.update(crc_of(b));
                    self.out.write_all(b)?;
                }
            }
        } else {
            self.spill_run(false)?;
            self.spill.wait()?;
            let encode = |g: &crate::bam_merge::Group| encode_slice(g.records());
            merge_runs(&self.spill, encode, |b| {
                slices_crc.update(crc_of(b));
                self.out.write_all(b)
            })?;
        }
        self.out.write_all(&0u32.to_le_bytes())?;
        self.out.write_all(&slices_crc.sum().to_le_bytes())?;
        self.out.finish()
    }

    /// Move the buffer out as the next run: written by a Rayon task (`background`) or here.
    fn spill_run(&mut self, background: bool) -> io::Result<()> {
        if self.buf.recs.is_empty() {
            return Ok(());
        }
        self.spill.wait()?; // before the new buffer grows
        let buf = std::mem::take(&mut self.buf);
        self.spill.spill(background, move |w| write_run(buf, w))
    }
}

/// Sort `buf` and write it as one run; it is freed here, off the caller's thread.
fn write_run(mut buf: RecordBuf, w: &mut RunWriter) -> io::Result<()> {
    buf.sort();
    for sup in buf.recs.chunks(GROUP * GROUPS_PER_WRITE) {
        let encode = |c: &[(RunKey, usize, usize)]| {
            let mut out = Vec::new();
            c.iter()
                .try_for_each(|r| push_run_entry(&mut out, r.0, buf.get(r)))?;
            gzip_member(&out)
        };
        let members: Vec<Vec<u8>> = sup
            .par_chunks(GROUP)
            .map(encode)
            .collect::<io::Result<_>>()?;
        members.iter().try_for_each(|b| w.write_all(b))?;
    }
    Ok(())
}

/// Encode pairs `base..` as records: read name, both mates' coordinates, the spans/CIGAR stream
/// (with its length) and the base-difference/quality stream.
fn encode_records<C: ContigView>(
    contigs: &[C],
    pairs: &[FastqPair],
    mates: &[MatePair],
    base: u64,
) -> io::Result<RecordBuf> {
    let (mut buf, mut spans) = (RecordBuf::default(), Vec::new());
    for (index, (p, (m1, m2))) in (base..).zip(pairs.iter().zip(mates)) {
        let start = buf.bytes.len();
        let out = &mut buf.bytes;
        let name = &p.id.as_bytes()[..p.id.len().min(255)];
        out.push(u8::try_from(name.len()).unwrap_or(u8::MAX));
        out.extend_from_slice(name);
        let sides = [
            (&p.r1, p.q1.as_slice(), m1.as_ref()),
            (&p.r2, p.q2.as_slice(), m2.as_ref()),
        ];
        spans.clear();
        for (read, _, mate) in sides {
            let (flags, chrom, pos) = mate.map_or((0, 0, 0), mate_coord);
            out.extend_from_slice(&[flags, chrom]);
            out.extend_from_slice(&pos.to_le_bytes());
            if let Some(m) = mate {
                encode_mate_spans_cigar(&mut spans, m, read.len);
            }
        }
        let n = u32::try_from(spans.len()).map_err(io::Error::other)?;
        out.extend_from_slice(&n.to_le_bytes());
        out.extend_from_slice(&spans);
        for (read, qual, mate) in sides {
            encode_read_diff(out, contigs, (read, qual), mate);
        }
        let (chrom, pos) = m1
            .or(*m2)
            .map_or((u8::MAX, u32::MAX), |a| (a.chrom_id, a.start_pos()));
        let end = buf.bytes.len();
        buf.recs.push(((chrom, pos, index, false), start, end));
    }
    Ok(buf)
}

type Record<'a> = (&'a [u8], [Option<(u8, u8, u32)>; 2], &'a [u8], &'a [u8]);

/// `(read name, mate coordinates, spans/CIGAR bytes, difference/quality bytes)` of a record.
fn split_record(rec: &[u8]) -> Option<Record<'_>> {
    let (&n, rest) = rec.split_first()?;
    let (name, mut rest) = rest.split_at_checked(usize::from(n))?;
    let mut coords = [None; 2];
    for c in &mut coords {
        let (&[flags, chrom, p0, p1, p2, p3], tail) = rest.split_first_chunk::<6>()?;
        let pos = u32::from_le_bytes([p0, p1, p2, p3]);
        *c = (flags != 0).then_some((flags, chrom, pos));
        rest = tail;
    }
    let (len, rest) = rest.split_first_chunk::<4>()?;
    let len = usize::try_from(u32::from_le_bytes(*len)).ok()?;
    let (spans, diff) = rest.split_at_checked(len)?;
    Some((name, coords, spans, diff))
}

/// Assemble and compress one slice (four columnar streams and their checksum) from its records in
/// final order.
fn encode_slice<'a>(recs: impl ExactSizeIterator<Item = &'a [u8]>) -> io::Result<Vec<u8>> {
    let n = u32::try_from(recs.len()).map_err(io::Error::other)?;
    let mut st: ColumnarStreams = Default::default();
    let (mut prev_name, mut prev_coord) = (&[][..], None);
    for rec in recs {
        let (name, coords, spans, diff) =
            split_record(rec).ok_or_else(|| io::Error::other("corrupt PCRM sort record"))?;
        encode_qname_delta(&mut st[0], &mut prev_name, name);
        for c in coords {
            encode_mate_coord_flag(&mut st[1], &mut prev_coord, c);
        }
        st[2].extend_from_slice(spans);
        st[3].extend_from_slice(diff);
    }
    let mut out = Vec::with_capacity(16 * 1024);
    out.extend_from_slice(&n.to_le_bytes());
    for raw in &st {
        write_deflate_stream(&mut out, raw)?;
    }
    push_crc(&mut out);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cram::{read_cram_fragments, write_paired_cram_file_with_rg_and_cl};
    use crate::fasta::FastaContig;
    use pulsar_core::aligner::MateAlignment;
    use pulsar_core::config::sha256_hex;
    use pulsar_core::realign::RealignTier;
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::AlignedSpan;

    fn mate(chrom: u8, start: u32, is_rc: bool) -> MateAlignment {
        MateAlignment::single_span(
            (chrom, is_rc, RealignTier::Tier0HammingVcf),
            (1, 0, 0, 0),
            (0, 40),
            AlignedSpan::new(start, start + 40, 40),
        )
    }

    /// 9,000 pairs (three slices) with position ties, unmapped mates, mismatches and a 300 B name.
    fn fixture() -> (Vec<FastaContig>, Vec<FastqPair>, Vec<MatePair>) {
        let contigs = ["chr1", "chr2"].map(|n| FastaContig {
            name: n.to_owned(),
            seq: b"ACGGT".repeat(5_000),
        });
        let q: Vec<u8> = (0..40u8).map(|i| 33 + (i % 40)).collect();
        let r = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
        let row = |k: u32| {
            let p = FastqPair {
                id: if k == 77 {
                    "n".repeat(300)
                } else {
                    format!("frag{k:05}")
                },
                r1: r,
                r2: r,
                q1: q.clone(),
                q2: q.clone(),
                long_seqs: None,
            };
            let m = match k % 4 {
                0 => (Some(mate(0, 500, false)), Some(mate(0, 700, true))),
                1 => (None, None),
                2 => (None, Some(mate(1, 100 + k, false))),
                _ => (Some(mate(1, 20_000 - k, true)), Some(mate(0, k, false))),
            };
            (p, m)
        };
        let (pairs, mates) = (0..9_000).map(row).unzip();
        (contigs.to_vec(), pairs, mates)
    }

    /// IO-10: spilling must not change a byte, for any run size.
    #[test]
    fn spilled_pcrm_is_byte_identical_to_the_in_memory_one() -> io::Result<()> {
        let (contigs, pairs, mates) = fixture();
        let p = std::env::temp_dir().join(format!("pulsar_pcrm_{}.cram", std::process::id()));
        let rg = (Some("@RG\tID:rg1\tSM:s"), Some("@PG\tID:pulsar"));
        write_paired_cram_file_with_rg_and_cl(&p, &contigs, &pairs, &mates, Some(rg))
            .map_err(io::Error::other)?;
        let whole = std::fs::read(&p)?;
        for spill in [700, 2_500, 8_999] {
            let mut w = SortingPcrmWriter::create(&p, &contigs, rg, spill)?;
            for (p, m) in pairs.chunks(600).zip(mates.chunks(600)) {
                w.push(&contigs, p, m)?;
            }
            assert!(!w.spill.is_empty(), "spill={spill} must spill");
            let digest = w.finish()?;
            let got = std::fs::read(&p)?;
            assert!(got == whole, "spill={spill} changed the PCRM");
            assert_eq!(digest, Some((sha256_hex(&got), got.len() as u64)));
        }
        let back = read_cram_fragments(&p, &contigs).map_err(io::Error::other)?;
        assert!(back.primary_records > 0);
        std::fs::remove_file(&p)
    }

    /// The end of each checksummed part of a container: the header, every slice, the terminator.
    fn part_ends(raw: &[u8]) -> Vec<usize> {
        let u32_at = |at: usize| {
            let b = raw[at..].first_chunk::<4>().copied().unwrap_or_default();
            u32::from_le_bytes(b) as usize
        };
        let mut at = CRAM_MAGIC.len();
        at += 4 + u32_at(at) + 4;
        let mut ends = vec![at];
        while u32_at(at) != 0 {
            at += 4;
            for _ in 0..4 {
                at += 4 + u32_at(at);
            }
            at += 4;
            ends.push(at);
        }
        ends.push(at + 8);
        ends
    }

    /// IO-P5: 241 of 400 damaged files used to be read without an error.
    #[test]
    fn a_damaged_pcrm_is_refused_and_one_without_checksums_is_read() -> io::Result<()> {
        let (contigs, pairs, mates) = fixture();
        let p = std::env::temp_dir().join(format!("pulsar_pcrm_crc_{}.cram", std::process::id()));
        write_paired_cram_file_with_rg_and_cl(&p, &contigs, &pairs, &mates, None)
            .map_err(io::Error::other)?;
        let raw = std::fs::read(&p)?;
        let read = |bytes: &[u8]| {
            std::fs::write(&p, bytes)?;
            read_cram_fragments(&p, &contigs).map_err(io::Error::other)
        };
        let want = read(&raw)?;
        let ends = part_ends(&raw);
        assert!(ends.len() == 5 && ends.last() == Some(&raw.len()));

        let v1: Vec<u8> = [0].iter().chain(&ends).zip(&ends).fold(
            b"PCRM\x01\x00".to_vec(),
            |mut v, (&from, &to)| {
                v.extend_from_slice(&raw[from.max(6)..to - 4]);
                v
            },
        );
        let old = read(&v1)?;
        assert_eq!(old.primary_records, want.primary_records);
        assert_eq!(
            format!("{:?}", old.fragments),
            format!("{:?}", want.fragments)
        );

        let step = raw.len().div_ceil(150);
        for at in (0..64).chain((64..raw.len()).step_by(step)) {
            let mut bad = raw.clone();
            bad[at] ^= 1 << (at % 8);
            assert!(read(&bad).is_err(), "bit flip in byte {at}");
        }
        for end in &ends {
            assert!(read(&raw[..end - 1]).is_err(), "truncated before {end}");
        }
        let lost = [&raw[..ends[0]], &raw[ends[1]..]].concat();
        assert!(read(&lost).is_err(), "a lost slice");
        assert!(read(&[&raw[..], b"x"].concat()).is_err(), "appended data");
        std::fs::remove_file(&p)
    }
}
