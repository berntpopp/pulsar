//! Bounded-memory coordinate-sorted BAM writer (external merge sort).
//!
//! Pairs are buffered up to `spill_pairs`; each full buffer is coordinate-sorted, encoded and
//! written as a sorted run (one fast gzip member per 4,096 records) to an unlinked scratch file next
//! to the BAM by a Rayon task, while the caller keeps pushing (at most one run in flight).
//! `finish` k-way merges the runs into the BAM. Records sort by `(chrom, start, global pair index,
//! is_r2)`, the same key the in-memory writer uses, and are packed into BGZF blocks by the same
//! rule, so the BAM is byte-identical to one written from a single in-memory batch. The BAM is
//! written to `<out>.partial` and renamed to `<out>` by `finish`; the partial file is removed on
//! error or drop, and the runs vanish with the process.

use std::io::{self, Write};
use std::path::{Path, PathBuf};

use pulsar_core::index::rayon::prelude::*;

use crate::bai::{BaiBuilder, RecSpan, finish_index};
use crate::bam_merge::{Group, merge_runs_typed};
use crate::bam_write::{
    BamScratch, BgzfPacker, MatePair, StreamingBamWriter, chunk_records, encode_bam_record,
    record_position,
};
use crate::error::IoError;
use crate::fasta::ContigView;
use crate::fastq::FastqPair;
use crate::ga4gh::RecordStyle;
use crate::partial_file::OutputFile;
use crate::spill::{GROUP, GROUPS_PER_WRITE, RunWriter, SpillRuns, gzip_member, push_run_entry};

/// Pairs buffered in RAM before a sorted run is spilled to disk (`8 * 16,384`, ~130 MB for 2x150
/// PE; a second buffer may be on its way to disk). Exact multiple of the 16,384-pair stream chunk
/// so `Vec` never doubles past the cap.
pub const DEFAULT_SPILL_PAIRS: usize = 131_072;

/// Coordinate-sorted BAM writer whose memory is bounded by `spill_pairs`, not by input size.
#[derive(Debug)]
pub struct SortingBamWriter {
    out: StreamingBamWriter<OutputFile>,
    bam_path: PathBuf,
    n_refs: usize,
    spill_pairs: usize,
    pairs: Vec<FastqPair>,
    mates: Vec<MatePair>,
    next_index: u64,
    spill: SpillRuns,
    bai: Option<BaiBuilder>,
}

/// One full buffer on its way to a run, starting at global pair index `base`.
struct RunJob {
    pairs: Vec<FastqPair>,
    mates: Vec<MatePair>,
    base: u64,
    style: RecordStyle,
}

impl SortingBamWriter {
    /// Create `<path>.partial` (or `path` itself for `/dev/stdout`, a pipe, ...) and write the
    /// `SO:coordinate` BAM header.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_pairs: usize,
    ) -> Result<Self, IoError> {
        Self::create_with_scratch(path, contigs, rg_and_cl, spill_pairs, None)
    }

    /// Like [`Self::create`], routing unlinked sort spill files into `scratch_dir` when set.
    pub fn create_with_scratch<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_pairs: usize,
        scratch_dir: Option<&Path>,
    ) -> Result<Self, IoError> {
        let out = OutputFile::create(path, true)
            .and_then(|w| StreamingBamWriter::new(w, contigs, rg_and_cl))
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        Ok(Self {
            out,
            bam_path: path.to_path_buf(),
            n_refs: contigs.len(),
            spill_pairs: spill_pairs.max(1),
            pairs: Vec::new(),
            mates: Vec::new(),
            next_index: 0,
            spill: SpillRuns::new(path, scratch_dir),
            bai: None,
        })
    }

    /// Enable writing `<bam>.bai` atomically after the BAM is flushed and published.
    #[must_use]
    pub fn with_bai(mut self, enabled: bool) -> Self {
        self.bai = enabled.then(|| BaiBuilder::new(self.n_refs));
        self
    }

    /// Give uniquely mapped reads this `MAPQ` (`--mapq-unique`).
    #[must_use]
    pub const fn with_mapq_unique(mut self, mapq: Option<u8>) -> Self {
        self.out.style.mapq_unique = mapq;
        self
    }

    /// Move `pairs` (and copy their `mates`) into the buffer, spilling a sorted run when full.
    pub fn push(&mut self, pairs: &mut Vec<FastqPair>, mates: &[MatePair]) -> io::Result<()> {
        if pairs.len() != mates.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BAM batch: pairs and mates differ in length",
            ));
        }
        self.pairs.append(pairs);
        self.mates.extend_from_slice(mates);
        if self.pairs.len() >= self.spill_pairs {
            self.spill_run(true)?;
        }
        Ok(())
    }

    /// Write every record in coordinate order plus the `BGZF` EOF block; returns the BAM's
    /// SHA-256 (hex) and size, hashed as it was written (`None` for a special output).
    pub fn finish(mut self) -> io::Result<Option<(String, u64)>> {
        if self.spill.is_empty() {
            self.out
                .write_chunk_indexed(&self.pairs, &self.mates, &mut self.bai)?;
        } else {
            self.spill_run(false)?;
            self.spill.wait()?;
            let want_bai = self.bai.is_some();
            let (out, bai) = (&mut self.out, &mut self.bai);
            merge_runs_typed(
                &self.spill,
                GROUP,
                |g| compress_group(g, want_bai),
                |(blocks, spans)| {
                    let base = out.bytes_written();
                    out.write_raw(blocks)?;
                    if let Some(idx) = bai.as_mut() {
                        idx.push_group(base, spans)?;
                    }
                    Ok(())
                },
            )?;
        }
        let existed = self.bam_path.is_file();
        let digest = self.out.finish()?.finish()?;
        // No digest: a stream, which replaces no file even if stdout is redirected to one.
        finish_index(self.bai, &self.bam_path, existed && digest.is_some())?;
        Ok(digest)
    }

    /// Move the buffer out as the next run: written by a Rayon task (`background`) or here.
    fn spill_run(&mut self, background: bool) -> io::Result<()> {
        if self.pairs.is_empty() {
            return Ok(());
        }
        self.spill.wait()?; // before the new buffers are allocated
        let cap = if background { self.spill_pairs } else { 0 };
        let job = RunJob {
            pairs: std::mem::replace(&mut self.pairs, Vec::with_capacity(cap)),
            mates: std::mem::replace(&mut self.mates, Vec::with_capacity(cap)),
            base: self.next_index,
            style: self.out.style.clone(),
        };
        self.next_index += u64::try_from(job.pairs.len()).map_err(io::Error::other)?;
        self.spill.spill(background, move |w| job.write(w))
    }
}

impl RunJob {
    /// Sort, encode and write the run; the buffer is freed here, off the caller's thread.
    fn write(self, w: &mut RunWriter) -> io::Result<()> {
        let data = (self.pairs.as_slice(), self.mates.as_slice());
        let (base, style) = (self.base, &self.style);
        for sup in chunk_records(data.0, data.1).chunks(GROUP * GROUPS_PER_WRITE) {
            for bytes in sup
                .par_chunks(GROUP)
                .map(|c| encode_run_group(c, data, base, style))
                .collect::<io::Result<Vec<_>>>()?
            {
                w.write_all(&bytes)?;
            }
        }
        Ok(())
    }
}

/// Encode one group of BAM records as run entries in a gzip member.
fn encode_run_group(
    recs: &[(usize, bool)],
    data: (&[FastqPair], &[MatePair]),
    base: u64,
    style: &RecordStyle,
) -> io::Result<Vec<u8>> {
    let (mut out, mut scratch) = (Vec::new(), BamScratch::default());
    for &(i, is_r2) in recs {
        scratch.rec.clear();
        encode_bam_record(&mut scratch, data, (i, is_r2), style);
        let (chrom, pos) = record_position(data.1, i, is_r2);
        let index = base + u64::try_from(i).map_err(io::Error::other)?;
        push_run_entry(&mut out, (chrom, pos, index, is_r2), &scratch.rec)?;
    }
    gzip_member(&out)
}

/// The BGZF blocks (and optional relative BAI spans) of one packing group.
fn compress_group(g: &Group, want_bai: bool) -> io::Result<(Vec<u8>, Vec<RecSpan>)> {
    let mut packer = BgzfPacker::new(want_bai);
    g.records().try_for_each(|r| packer.push(r))?;
    packer.finish_indexed()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_min::write_paired_bam_file_with_rg_and_cl;
    use crate::bam_write::encode_bam_header_bytes;
    use crate::fasta::FastaContig;
    use crate::partial_file::is_special_file;
    use flate2::read::MultiGzDecoder;
    use pulsar_core::aligner::MateAlignment;
    use pulsar_core::config::sha256_hex;
    use pulsar_core::index::rayon;
    use pulsar_core::realign::RealignTier;
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::AlignedSpan;
    use std::io::Read;
    use std::path::PathBuf;

    fn mate(chrom: u8, start: u32, is_rc: bool) -> MateAlignment {
        let span = AlignedSpan::new(start, start + 40, 40);
        MateAlignment::single_span(
            (chrom, is_rc, RealignTier::Tier0HammingVcf),
            (1, 0, 0, 0),
            (0, 40),
            span,
        )
    }

    /// 20 pairs: position ties across pairs, unmapped pairs, a single-end read, an unmapped mate,
    /// and one oversized unmapped read that spans several BGZF blocks.
    fn fixture() -> (Vec<FastqPair>, Vec<MatePair>) {
        let q: Vec<u8> = (0..40u8).map(|i| 33 + (i % 40)).collect();
        let r = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
        let mut pairs = Vec::new();
        let mut mates = Vec::new();
        for k in 0..20u32 {
            let mut p = FastqPair {
                id: format!("frag{k:02}"),
                r1: r,
                r2: r,
                q1: q.clone(),
                q2: q.clone(),
                long_seqs: None,
            };
            let m = match k % 5 {
                0 => (Some(mate(0, 500, false)), Some(mate(0, 700, true))), // ties every 5th pair
                1 => (None, None),
                2 => {
                    p.r2 = PackedRead2Bit::unpaired_empty();
                    (Some(mate(1, 100 + k, false)), None) // single-end
                }
                3 => (Some(mate(1, 9_000 - k * 7, true)), None), // mate unmapped
                _ => (
                    Some(mate(0, 3_000 - k * 11, false)),
                    Some(mate(1, 50 + k, true)),
                ),
            };
            pairs.push(p);
            mates.push(m);
        }
        let seq = vec![b'A'; 50_000];
        pairs[7] = FastqPair {
            id: "oversized".to_owned(),
            r1: PackedRead2Bit::from_ascii(&[], &[]),
            r2: PackedRead2Bit::from_ascii(b"ACGT", b"IIII"),
            q1: vec![b'I'; seq.len()],
            q2: b"IIII".to_vec(),
            long_seqs: Some(Box::new((seq, b"ACGT".to_vec()))),
        };
        mates[7] = (None, None);
        (pairs, mates)
    }

    fn contigs() -> Vec<FastaContig> {
        ["chr1", "chr2"]
            .map(|n| FastaContig {
                name: n.to_owned(),
                seq: b"ACGT".repeat(5_000),
            })
            .to_vec()
    }

    /// Write the fixture through `SortingBamWriter` in 3-pair chunks with `spill` pairs per run.
    fn write_sorted(path: &Path, spill: usize) -> io::Result<Vec<u8>> {
        let (pairs, mates) = fixture();
        let rg = (Some("@RG\tID:rg1\tSM:s"), Some("@PG\tID:pulsar"));
        let mut w =
            SortingBamWriter::create(path, &contigs(), rg, spill).map_err(io::Error::other)?;
        for (p, m) in pairs.chunks(3).zip(mates.chunks(3)) {
            w.push(&mut p.to_vec(), m)?;
        }
        let (sha, n) = w.finish()?.unwrap_or_default();
        let bam = std::fs::read(path)?;
        assert_eq!(
            (sha, n),
            (sha256_hex(&bam), bam.len() as u64),
            "digest of the file"
        );
        Ok(bam)
    }

    fn tmp(tag: &str) -> PathBuf {
        std::env::temp_dir().join(format!("pulsar_bam_sort_{tag}_{}.bam", std::process::id()))
    }

    #[test]
    fn spilled_runs_merge_to_the_same_bytes_as_one_in_memory_batch() -> io::Result<()> {
        let (pairs, mates) = fixture();
        let reference = tmp("ref");
        let rg = (Some("@RG\tID:rg1\tSM:s"), Some("@PG\tID:pulsar"));
        write_paired_bam_file_with_rg_and_cl(&reference, &contigs(), &pairs, &mates, rg)
            .map_err(io::Error::other)?;
        let want = std::fs::read(&reference)?;
        for spill in [1, 3, 4, 7, 20, 1_000] {
            let p = tmp(&format!("s{spill}"));
            let got = write_sorted(&p, spill)?;
            let _ = std::fs::remove_file(&p);
            assert_eq!(got, want, "spill_pairs = {spill}");
        }
        let _ = std::fs::remove_file(&reference);
        Ok(())
    }

    /// The `MAPQ` byte of every record, from memory and from merged runs.
    #[test]
    fn mapq_unique_replaces_the_mapq_of_reads_with_one_place() -> io::Result<()> {
        let (pairs, mut mates) = fixture();
        mates[0].0.as_mut().expect("mapped").nh = 2;
        let (path, rg) = (tmp("mapq"), (None, None));
        let mut expected: Vec<u8> = (pairs.iter().zip(&mates))
            .flat_map(|(p, (a, b))| [Some(a), (!p.r2.is_unpaired()).then_some(b)])
            .flatten()
            .map(|m| (m.as_ref()).map_or(0, |m| if m.nh > 1 { 3 } else { 255 }))
            .collect();
        expected.sort_unstable();
        for spill in [3, 1_000] {
            let w = SortingBamWriter::create(&path, &contigs(), rg, spill);
            let mut w = (w.map_err(io::Error::other)?).with_mapq_unique(Some(255));
            for (p, m) in pairs.chunks(3).zip(mates.chunks(3)) {
                w.push(&mut p.to_vec(), m)?;
            }
            w.finish()?;
            let mut bam = Vec::new();
            MultiGzDecoder::new(std::fs::File::open(&path)?).read_to_end(&mut bam)?;
            let header = encode_bam_header_bytes(&contigs(), None, None).len();
            let (mut pos, mut mapqs) = (header, Vec::new());
            while let Some(size) = bam.get(pos..pos + 4) {
                mapqs.push(bam[pos + 13]);
                pos += 4 + u32::from_le_bytes([size[0], size[1], size[2], size[3]]) as usize;
            }
            mapqs.sort_unstable();
            assert_eq!(mapqs, expected, "spill_pairs = {spill}");
        }
        std::fs::remove_file(&path)
    }

    #[test]
    fn background_runs_finish_in_a_one_thread_pool() -> io::Result<()> {
        // The only worker waits for its own spawned run task: it must run it, not block on it.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .map_err(io::Error::other)?;
        let (a, b) = (tmp("pool1"), tmp("pool1_ref"));
        let got = pool.install(|| write_sorted(&a, 3))?;
        let want = write_sorted(&b, 1_000)?;
        let _ = (std::fs::remove_file(&a), std::fs::remove_file(&b));
        assert_eq!(got, want);
        Ok(())
    }

    #[test]
    fn spilled_output_is_coordinate_sorted_with_so_coordinate_header() -> io::Result<()> {
        let p = tmp("order");
        let bam = write_sorted(&p, 2)?;
        let _ = std::fs::remove_file(&p);
        let mut raw = Vec::new();
        MultiGzDecoder::new(bam.as_slice()).read_to_end(&mut raw)?;
        let text = String::from_utf8_lossy(&raw[..300]);
        assert!(text.contains("SO:coordinate") && !text.contains("SO:unsorted"));
        let l_text = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
        let mut at = 8 + l_text;
        let n_ref = u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
        at += 4;
        for _ in 0..n_ref {
            let l_name =
                u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
            at += 4 + l_name + 4;
        }
        let mut keys = Vec::new();
        while at < raw.len() {
            let i32_at =
                |o: usize| i32::from_le_bytes([raw[o], raw[o + 1], raw[o + 2], raw[o + 3]]);
            let block =
                u32::from_le_bytes([raw[at], raw[at + 1], raw[at + 2], raw[at + 3]]) as usize;
            let (ref_id, pos) = (i32_at(at + 4), i32_at(at + 8));
            keys.push((ref_id < 0, ref_id, pos));
            at += 4 + block;
        }
        assert_eq!(
            keys.len(),
            37,
            "every record written once (3 single-end of 20 pairs)"
        );
        assert!(
            keys.windows(2).all(|w| w[0] <= w[1]),
            "coordinate order: {keys:?}"
        );
        Ok(())
    }

    #[test]
    fn non_file_output_is_written_in_place_and_mismatched_batches_are_rejected() -> io::Result<()> {
        let dev_null = Path::new("/dev/null");
        // `-o /dev/stdout > x.bam`: the symlink resolves to a regular file, still not ours to rename.
        for special in [
            dev_null,
            Path::new("/dev/stdout"),
            Path::new("/proc/self/fd/1"),
        ] {
            assert!(is_special_file(special), "{}", special.display());
        }
        assert!(
            !is_special_file(Path::new("/dev/shm/x.bam")),
            "tmpfs paths are regular outputs"
        );
        // `-o link.bam` with link.bam -> real.bam: published as real.bam, never renamed over the link.
        let (real, link) = (tmp("real"), tmp("link"));
        std::fs::write(&real, b"")?;
        let _ = std::fs::remove_file(&link);
        std::os::unix::fs::symlink(&real, &link)?;
        let bam = write_sorted(&link, 3)?;
        assert!(std::fs::symlink_metadata(&link)?.is_symlink());
        assert_eq!(std::fs::read(&real)?, bam);
        let _ = (std::fs::remove_file(&link), std::fs::remove_file(&real));
        let (pairs, mates) = fixture();
        let mut w = SortingBamWriter::create(dev_null, &contigs(), (None, None), 2)
            .map_err(io::Error::other)?;
        w.push(&mut pairs.clone(), &mates)?;
        w.spill.wait()?; // the run is written by a Rayon task
        assert!(w.push(&mut pairs.clone(), &mates[..1]).is_err());
        assert_eq!(w.finish()?, None, "a special output is not hashed");
        Ok(())
    }

    #[test]
    fn a_truncated_run_fails_the_merge_instead_of_truncating_the_bam() -> io::Result<()> {
        let p = tmp("truncated");
        let (pairs, mates) = fixture();
        let mut w =
            SortingBamWriter::create(&p, &contigs(), (None, None), 4).map_err(io::Error::other)?;
        for (p, m) in pairs.chunks(4).zip(mates.chunks(4)) {
            w.push(&mut p.to_vec(), m)?;
        }
        w.spill.wait()?;
        let ext = w.spill.extents()[1];
        let file = w.spill.file().ok_or_else(|| io::Error::other("no spill"))?;
        file.set_len(ext.off + (ext.len >> 1))?;
        let res = w.finish();
        assert!(res.is_err(), "merge must fail on a truncated run");
        assert!(!p.exists(), "no BAM is published");
        Ok(())
    }

    /// IO-11: nothing but `<out>.partial` exists on disk while (and after) runs are written, so a
    /// `SIGKILL` cannot leave gigabytes of runs behind.
    #[test]
    fn runs_have_no_name_on_disk_and_only_finish_publishes_the_bam() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_bam_spill_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let p = dir.join("x.bam");
        let names = || -> io::Result<Vec<String>> {
            let it = std::fs::read_dir(&dir)?;
            it.map(|e| Ok(e?.file_name().to_string_lossy().into_owned()))
                .collect()
        };
        let (pairs, mates) = fixture();
        let mut w =
            SortingBamWriter::create(&p, &contigs(), (None, None), 2).map_err(io::Error::other)?;
        w.push(&mut pairs.clone(), &mates)?;
        w.spill.wait()?;
        assert!(w.spill.extents()[0].len > 0, "a run was spilled");
        assert_eq!(names()?, ["x.bam.partial"]);
        drop(w);
        assert!(
            names()?.is_empty(),
            "dropped writer removes its partial BAM"
        );
        write_sorted(&p, 2)?;
        assert_eq!(names()?, ["x.bam"]);
        std::fs::remove_dir_all(&dir)
    }

    /// ID-03: `DEFAULT_SPILL_PAIRS` (`131_072 = 8 * 16_384`) fills exactly without `Vec` doubling.
    #[test]
    fn default_spill_pairs_matches_stream_chunk_without_vec_doubling() -> io::Result<()> {
        assert_eq!(DEFAULT_SPILL_PAIRS, 131_072);
        let p = tmp("cap_131072");
        let mut w = SortingBamWriter::create(&p, &contigs(), (None, None), DEFAULT_SPILL_PAIRS)
            .map_err(io::Error::other)?;
        let empty = FastqPair {
            id: String::new(),
            r1: PackedRead2Bit::unpaired_empty(),
            r2: PackedRead2Bit::unpaired_empty(),
            q1: Vec::new(),
            q2: Vec::new(),
            long_seqs: None,
        };
        let chunk_m = vec![(None, None); 16_384];
        // Run 1: 7 chunks reach 114,688 with capacity == 131,072; the 8th hits 131,072 and spills.
        for _ in 0..7 {
            w.push(&mut vec![empty.clone(); 16_384], &chunk_m)?;
        }
        assert_eq!(w.pairs.capacity(), DEFAULT_SPILL_PAIRS);
        assert_eq!(w.mates.capacity(), DEFAULT_SPILL_PAIRS);
        w.push(&mut vec![empty.clone(); 16_384], &chunk_m)?;
        assert_eq!(w.pairs.capacity(), DEFAULT_SPILL_PAIRS);
        assert_eq!(w.mates.capacity(), DEFAULT_SPILL_PAIRS);
        // Run 2: pre-allocated capacity stays exact across all 7 chunks before the next spill.
        for _ in 0..7 {
            w.push(&mut vec![empty.clone(); 16_384], &chunk_m)?;
        }
        assert_eq!(w.pairs.capacity(), DEFAULT_SPILL_PAIRS);
        assert_eq!(w.mates.capacity(), DEFAULT_SPILL_PAIRS);
        drop(w);
        Ok(())
    }

    fn stress_fixture(n_pairs: usize) -> (Vec<FastqPair>, Vec<MatePair>) {
        let q: Vec<u8> = (0..40u8).map(|i| 33 + (i % 40)).collect();
        let r = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
        (0..n_pairs)
            .map(|k| {
                let k32 = u32::try_from(k).unwrap_or(0);
                let p = FastqPair {
                    id: format!("s{k:05}"),
                    r1: r,
                    r2: r,
                    q1: q.clone(),
                    q2: q.clone(),
                    long_seqs: None,
                };
                let m = match k % 4 {
                    0 => (
                        Some(mate(0, 500 + (k32 % 97), false)),
                        Some(mate(0, 700, true)),
                    ),
                    1 => (None, None),
                    2 => (None, Some(mate(1, 100 + (k32 % 503), false))),
                    _ => (
                        Some(mate(1, 9_000 - (k32 % 4_000), true)),
                        Some(mate(0, k32 % 300, false)),
                    ),
                };
                (p, m)
            })
            .unzip()
    }

    fn run_dual_spill(
        dir: &Path,
        tag: &str,
        (pairs, mates): (&[FastqPair], &[MatePair]),
        spill_pairs: usize,
    ) -> io::Result<(String, String, usize)> {
        let contigs = contigs();
        let bam_p = dir.join(format!("{tag}.bam"));
        let pcrm_p = dir.join(format!("{tag}.pcrm"));
        let mut bam_w = SortingBamWriter::create_with_scratch(
            &bam_p,
            &contigs,
            (None, None),
            spill_pairs,
            Some(dir),
        )
        .map_err(io::Error::other)?;
        let mut pcrm_w = crate::cram_sort::SortingPcrmWriter::create_with_scratch(
            &pcrm_p,
            &contigs,
            (None, None),
            spill_pairs,
            Some(dir),
        )?;
        for (p, m) in pairs.chunks(2).zip(mates.chunks(2)) {
            pcrm_w.push(&contigs, p, m)?;
            bam_w.push(&mut p.to_vec(), m)?;
        }
        bam_w.spill.wait()?;
        let n_extents = bam_w.spill.extents().len();
        let (bam_sha, _) = bam_w.finish()?.unwrap_or_default();
        let (pcrm_sha, _) = pcrm_w.finish()?.unwrap_or_default();
        let _ = (std::fs::remove_file(&bam_p), std::fs::remove_file(&pcrm_p));
        Ok((bam_sha, pcrm_sha, n_extents))
    }

    /// Wave 1 P1.2 fd stress: 1,200 spilled runs through `SortingBamWriter::push` and
    /// `SortingPcrmWriter::push` simultaneously (passes under `ulimit -n 256` with 0 EMFILE),
    /// producing SHA-256-identical BAM and PCRM to the in-memory path at 1T == 3T == 16T.
    #[test]
    fn fd_stress_1200_runs_bam_and_pcrm_simultaneously() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_fd_stress_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let (pairs, mates) = stress_fixture(2_400);
        let (ref_bam, ref_pcrm, ref_ext) = run_dual_spill(&dir, "ref", (&pairs, &mates), 10_000)?;
        assert_eq!(ref_ext, 0, "reference must stay in memory");
        for threads in [1usize, 3, 16] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(io::Error::other)?;
            let (bam_sha, pcrm_sha, n_ext) =
                pool.install(|| run_dual_spill(&dir, &format!("t{threads}"), (&pairs, &mates), 2))?;
            assert_eq!(n_ext, 1_200, "threads={threads} must spill 1,200 runs");
            assert_eq!(bam_sha, ref_bam, "BAM SHA-256 mismatch at {threads}T");
            assert_eq!(pcrm_sha, ref_pcrm, "PCRM SHA-256 mismatch at {threads}T");
        }
        std::fs::remove_dir_all(&dir)
    }
}
