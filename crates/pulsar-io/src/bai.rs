//! Standard BAM v1 index (`.bai`, `SAMv1` Section 5.1) builder and serializer.
//!
//! Tracks exact BGZF virtual offsets `(coffset << 16) | uoffset` as compressed blocks are emitted,
//! coalesces chunks within the same BGZF block per bin, maintains the 16 kb linear index with
//! backwards gap-filling, emits pseudo-bin `37450` (contig span and mapped/unmapped counts) plus
//! trailing `n_no_coor`, and publishes `<out>.bam.bai` atomically only after the BAM is complete.
//!
//! Bins are written in deterministic ascending `BTreeMap` order (clean-room `SAMv1` Section 5.1;
//! unlike `htslib`'s unsorted `khash` bucket order, all semantic fields — `lidx`, `37450`,
//! `n_no_coor`, and `samtools view`/`idxstats` results — match `samtools index -b`).

use std::collections::BTreeMap;
use std::io::{self, ErrorKind};
use std::path::{Path, PathBuf};

use crate::bam_write::compress_bgzf_block;
use crate::fasta::ContigView;
use crate::partial_file::{with_path, write_output};

const PSEUDO_BIN: u32 = 37_450;
const LINEAR_SHIFT: u32 = 14;
/// Maximum genomic coordinate representable in BAI v1 (`2^29 = 512 MiB`).
const MAX_BAI_POS: u32 = 1 << 29;
const BGZF_MAX_UNCOMPRESSED: usize = 65_280;

/// Standard `.bai` sidecar path (`<bam>.bai`) preserving arbitrary OS bytes.
#[must_use]
pub fn bai_path(bam_path: &Path) -> PathBuf {
    let mut name = bam_path.as_os_str().to_owned();
    name.push(".bai");
    PathBuf::from(name)
}

/// After the BAM is published at `bam_path`: write its index, or, without one, remove the index of
/// the BAM it `replaced`, which would send region queries to wrong offsets.
pub(crate) fn finish_index(
    bai: Option<BaiBuilder>,
    bam_path: &Path,
    replaced: bool,
) -> io::Result<()> {
    if let Some(bai) = bai {
        return bai.write_to(bam_path);
    }
    if !replaced {
        return Ok(());
    }
    let old = bai_path(bam_path);
    match std::fs::remove_file(&old) {
        Err(e) if e.kind() != ErrorKind::NotFound => {
            let msg = format!("the BAM is complete, but its outdated index cannot be removed: {e}");
            Err(with_path(&old, &io::Error::new(e.kind(), msg)))
        }
        _ => Ok(()),
    }
}

/// Fail if a contig is too long for a BAI index: before a run, not when its BAM is finished.
///
/// # Errors
/// Names the first contig longer than 2^29 bp.
pub fn check_contigs<C: ContigView>(contigs: &[C]) -> io::Result<()> {
    let long = |c: &&C| c.contig_seq().len() > MAX_BAI_POS as usize;
    contigs.iter().find(long).map_or(Ok(()), |c| {
        let msg = format!(
            "contig '{}' is longer than {MAX_BAI_POS} bp, the limit of a BAI index; run without \
             --write-bai and use `samtools index -c`",
            c.contig_name()
        );
        Err(io::Error::new(ErrorKind::InvalidInput, msg))
    })
}

/// Minimal coordinate/bin metadata parsed from one encoded BAM record.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RecMeta {
    pub(crate) tid: i32,
    pub(crate) pos: i32,
    pub(crate) end_pos: u32,
    pub(crate) bin: u16,
    pub(crate) is_unmapped: bool,
}

/// One record's metadata paired with BGZF virtual offsets relative to its packed group (`0`-based).
#[derive(Debug, Clone, Copy)]
pub(crate) struct RecSpan {
    pub(crate) meta: RecMeta,
    pub(crate) rel_beg: u64,
    pub(crate) rel_end: u64,
}

/// Sum reference-consuming CIGAR operations (`M`, `D`, `N`, `=`, `X`).
#[must_use]
pub(crate) fn cigar_ref_len(cigar: &[u32]) -> u32 {
    let mut total = 0u32;
    for &w in cigar {
        if matches!(w & 0xF, 0 | 2 | 3 | 7 | 8) {
            total = total.saturating_add(w >> 4);
        }
    }
    total
}

/// Extract BAI indexing metadata from an encoded BAM v1 record (`[block_size][core...]`).
pub(crate) fn parse_rec_meta(rec: &[u8]) -> io::Result<RecMeta> {
    if rec.len() < 36 {
        return Err(io::Error::new(
            ErrorKind::InvalidData,
            "BAI: truncated BAM record header",
        ));
    }
    let tid = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
    let pos = i32::from_le_bytes([rec[8], rec[9], rec[10], rec[11]]);
    let l_rn = usize::from(rec[12]);
    let bin = u16::from_le_bytes([rec[14], rec[15]]);
    let n_cigar = usize::from(u16::from_le_bytes([rec[16], rec[17]]));
    let flag = u16::from_le_bytes([rec[18], rec[19]]);
    let is_unmapped = (flag & 0x0004) != 0;
    let end_pos = if tid < 0 || pos < 0 {
        0
    } else {
        let pos_u = u32::try_from(pos).unwrap_or(0);
        let rlen = if is_unmapped {
            1
        } else {
            let cig_start = 36 + l_rn;
            let cig_end = cig_start + n_cigar * 4;
            if cig_end > rec.len() {
                return Err(io::Error::new(
                    ErrorKind::InvalidData,
                    "BAI: truncated BAM CIGAR array",
                ));
            }
            let mut total = 0u32;
            for &chunk in rec[cig_start..cig_end].as_chunks::<4>().0 {
                let w = u32::from_le_bytes(chunk);
                if matches!(w & 0xF, 0 | 2 | 3 | 7 | 8) {
                    total = total.saturating_add(w >> 4);
                }
            }
            total.max(1)
        };
        pos_u.saturating_add(rlen)
    };
    Ok(RecMeta {
        tid,
        pos,
        end_pos,
        bin,
        is_unmapped,
    })
}

/// Compress `raw` into consecutive `<= 65,280`-byte BGZF blocks and resolve relative virtual offsets
/// for every `(meta, u_start, u_end)` queued in `pending`.
pub(crate) fn flush_bgzf_with_spans(
    out: &mut Vec<u8>,
    raw: &[u8],
    pending: &mut Vec<(RecMeta, usize, usize)>,
    spans: &mut Vec<RecSpan>,
) -> io::Result<()> {
    let mut blk_offs = Vec::with_capacity(raw.len().div_ceil(BGZF_MAX_UNCOMPRESSED));
    for part in raw.chunks(BGZF_MAX_UNCOMPRESSED) {
        blk_offs.push(u64::try_from(out.len()).map_err(io::Error::other)?);
        out.extend_from_slice(&compress_bgzf_block(part)?);
    }
    let end_c_off = u64::try_from(out.len()).map_err(io::Error::other)?;
    let raw_len = raw.len();
    let voff = |u: usize, is_end: bool| -> io::Result<u64> {
        if is_end && u == raw_len {
            return Ok(end_c_off << 16);
        }
        #[expect(clippy::integer_division, reason = "exact BGZF block index")]
        let blk_idx = u / BGZF_MAX_UNCOMPRESSED;
        let blk = blk_offs
            .get(blk_idx)
            .copied()
            .ok_or_else(|| io::Error::other("BAI: BGZF block index out of range"))?;
        let u_in = u64::try_from(u % BGZF_MAX_UNCOMPRESSED).map_err(io::Error::other)?;
        Ok((blk << 16) | u_in)
    };
    for (meta, u_start, u_end) in pending.drain(..) {
        spans.push(RecSpan {
            meta,
            rel_beg: voff(u_start, false)?,
            rel_end: voff(u_end, true)?,
        });
    }
    Ok(())
}

#[derive(Debug, Default)]
struct RefIndex {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
}

/// Incremental BAI v1 builder fed in coordinate order as packed BGZF groups are written.
#[derive(Debug)]
pub struct BaiBuilder {
    refs: Vec<RefIndex>,
    n_no_coor: u64,
}

impl BaiBuilder {
    /// Create a builder for a BAM with `n_refs` reference sequences.
    #[must_use]
    pub fn new(n_refs: usize) -> Self {
        Self {
            refs: (0..n_refs).map(|_| RefIndex::default()).collect(),
            n_no_coor: 0,
        }
    }

    /// Record all spans from one packed group written starting at compressed byte offset `base_c_off`.
    pub(crate) fn push_group(&mut self, base_c_off: u64, spans: &[RecSpan]) -> io::Result<()> {
        let base_voff = base_c_off << 16;
        for &s in spans {
            let (v_beg, v_end) = (base_voff + s.rel_beg, base_voff + s.rel_end);
            let m = s.meta;
            if m.tid < 0 || m.pos < 0 {
                self.n_no_coor += 1;
                continue;
            }
            if m.end_pos > MAX_BAI_POS {
                return Err(io::Error::new(
                    ErrorKind::InvalidInput,
                    format!("BAI v1 does not support coordinates > {MAX_BAI_POS} bp"),
                ));
            }
            let tid = usize::try_from(m.tid).map_err(io::Error::other)?;
            let r = self.refs.get_mut(tid).ok_or_else(|| {
                io::Error::new(ErrorKind::InvalidInput, format!("BAI: invalid tid {tid}"))
            })?;
            if r.n_mapped + r.n_unmapped == 0 {
                r.off_beg = v_beg;
            }
            r.off_end = v_end;
            if m.is_unmapped {
                r.n_unmapped += 1;
            } else {
                r.n_mapped += 1;
            }
            let chunks = r.bins.entry(u32::from(m.bin)).or_default();
            if let Some(last) = chunks.last_mut()
                && (last.1 >> 16) == (v_beg >> 16)
            {
                last.1 = v_end;
            } else {
                chunks.push((v_beg, v_end));
            }
            let beg_i = (usize::try_from(m.pos).unwrap_or(0)) >> LINEAR_SHIFT;
            let end_i = (m.end_pos.saturating_sub(1) as usize) >> LINEAR_SHIFT;
            if r.linear.len() <= end_i {
                r.linear.resize(end_i + 1, 0);
            }
            for slot in &mut r.linear[beg_i..=end_i] {
                if *slot == 0 {
                    *slot = v_beg;
                }
            }
        }
        Ok(())
    }

    /// Serialize the complete BAI v1 binary payload.
    pub fn encode(&self) -> io::Result<Vec<u8>> {
        let mut out = Vec::with_capacity(16 + self.refs.len() * 64);
        out.extend_from_slice(b"BAI\x01");
        let n_ref = i32::try_from(self.refs.len()).map_err(io::Error::other)?;
        out.extend_from_slice(&n_ref.to_le_bytes());
        for r in &self.refs {
            encode_ref(&mut out, r)?;
        }
        out.extend_from_slice(&self.n_no_coor.to_le_bytes());
        Ok(out)
    }

    /// Atomically publish `<bam_path>.bai` via `.partial` rename; call strictly after BAM EOF/flush.
    pub fn write_to(&self, bam_path: &Path) -> io::Result<()> {
        let bytes = self.encode()?;
        write_output(&bai_path(bam_path), &bytes)
    }
}

fn encode_ref(out: &mut Vec<u8>, r: &RefIndex) -> io::Result<()> {
    let has_meta = r.n_mapped + r.n_unmapped > 0;
    let n_bin = i32::try_from(r.bins.len() + usize::from(has_meta)).map_err(io::Error::other)?;
    out.extend_from_slice(&n_bin.to_le_bytes());
    for (&bin, chunks) in &r.bins {
        out.extend_from_slice(&bin.to_le_bytes());
        let n_chunk = i32::try_from(chunks.len()).map_err(io::Error::other)?;
        out.extend_from_slice(&n_chunk.to_le_bytes());
        for &(u, v) in chunks {
            out.extend_from_slice(&u.to_le_bytes());
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    if has_meta {
        out.extend_from_slice(&PSEUDO_BIN.to_le_bytes());
        out.extend_from_slice(&2i32.to_le_bytes());
        for word in [r.off_beg, r.off_end, r.n_mapped, r.n_unmapped] {
            out.extend_from_slice(&word.to_le_bytes());
        }
    }
    let mut lin = r.linear.clone();
    let mut next_non_zero = 0u64;
    for slot in lin.iter_mut().rev() {
        if *slot == 0 {
            *slot = next_non_zero;
        } else {
            next_non_zero = *slot;
        }
    }
    let n_intv = i32::try_from(lin.len()).map_err(io::Error::other)?;
    out.extend_from_slice(&n_intv.to_le_bytes());
    for off in lin {
        out.extend_from_slice(&off.to_le_bytes());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_sort::SortingBamWriter;
    use crate::fasta::FastaContig;
    use crate::fastq::FastqPair;
    use pulsar_core::aligner::MateAlignment;
    use pulsar_core::realign::RealignTier;
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::AlignedSpan;
    use std::process::Command;

    type ParsedRef = (BTreeMap<u32, Vec<(u64, u64)>>, Vec<u64>);

    #[derive(Debug, PartialEq, Eq)]
    struct ParsedBai {
        refs: Vec<ParsedRef>,
        n_no_coor: u64,
    }

    fn parse_bai(data: &[u8]) -> ParsedBai {
        assert_eq!(&data[..4], b"BAI\x01");
        let mut at = 4;
        let i32_at = |d: &[u8], o: &mut usize| -> i32 {
            let v = i32::from_le_bytes([d[*o], d[*o + 1], d[*o + 2], d[*o + 3]]);
            *o += 4;
            v
        };
        let u32_at = |d: &[u8], o: &mut usize| -> u32 {
            let v = u32::from_le_bytes([d[*o], d[*o + 1], d[*o + 2], d[*o + 3]]);
            *o += 4;
            v
        };
        let u64_at = |d: &[u8], o: &mut usize| -> u64 {
            let v = u64::from_le_bytes([
                d[*o],
                d[*o + 1],
                d[*o + 2],
                d[*o + 3],
                d[*o + 4],
                d[*o + 5],
                d[*o + 6],
                d[*o + 7],
            ]);
            *o += 8;
            v
        };
        let n_ref = usize::try_from(i32_at(data, &mut at)).expect("n_ref");
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let n_bin = usize::try_from(i32_at(data, &mut at)).expect("n_bin");
            let mut bins = BTreeMap::new();
            for _ in 0..n_bin {
                let bin = u32_at(data, &mut at);
                let n_chk = usize::try_from(i32_at(data, &mut at)).expect("n_chk");
                let mut chks = Vec::with_capacity(n_chk);
                for _ in 0..n_chk {
                    chks.push((u64_at(data, &mut at), u64_at(data, &mut at)));
                }
                bins.insert(bin, chks);
            }
            let n_intv = usize::try_from(i32_at(data, &mut at)).expect("n_intv");
            let mut intvs = Vec::with_capacity(n_intv);
            for _ in 0..n_intv {
                intvs.push(u64_at(data, &mut at));
            }
            refs.push((bins, intvs));
        }
        let n_no_coor = u64_at(data, &mut at);
        assert_eq!(at, data.len(), "no trailing bytes");
        ParsedBai { refs, n_no_coor }
    }

    fn mate(chrom: u8, start: u32, is_rc: bool) -> MateAlignment {
        let span = AlignedSpan::new(start, start + 40, 40);
        MateAlignment::single_span(
            (chrom, is_rc, RealignTier::Tier0HammingVcf),
            (1, 0, 0, 0),
            (0, 40),
            span,
        )
    }

    fn build_sr_bai_fixture() -> (
        Vec<FastaContig>,
        Vec<FastqPair>,
        Vec<crate::bam_write::MatePair>,
    ) {
        let contigs = vec![
            FastaContig {
                name: "chr1".to_owned(),
                seq: b"ACGT".repeat(60_000),
            },
            FastaContig {
                name: "chr2".to_owned(),
                seq: b"ACGT".repeat(10_000),
            },
            FastaContig {
                name: "chr3".to_owned(),
                seq: b"ACGT".repeat(30_000),
            },
        ];
        let q: Vec<u8> = (0..40u8).map(|i| 33 + (i % 40)).collect();
        let r = PackedRead2Bit::from_ascii(&b"ACGT".repeat(10), &q);
        let (mut pairs, mut mates) = (Vec::new(), Vec::new());
        for (k, &(c, pos, unmapped_mate)) in [
            (0u8, 100u32, false),
            (0, 50_000, false),
            (0, 120_000, true), // placed unmapped mate on chr1
            (2, 20_000, true),  // chr2 stays empty!
        ]
        .iter()
        .enumerate()
        {
            pairs.push(FastqPair {
                id: format!("p{k}"),
                r1: r,
                r2: r,
                q1: q.clone(),
                q2: q.clone(),
                long_seqs: None,
            });
            let m2 = (!unmapped_mate).then(|| mate(c, pos + 200, true));
            mates.push((Some(mate(c, pos, false)), m2));
        }
        pairs.push(FastqPair {
            id: "unplaced".to_owned(),
            r1: r,
            r2: r,
            q1: q.clone(),
            q2: q,
            long_seqs: None,
        });
        mates.push((None, None));
        (contigs, pairs, mates)
    }

    fn assert_samtools_bai_matches(dir: &Path, bam_p: &Path, parsed: &ParsedBai) -> io::Result<()> {
        if Command::new("samtools").arg("--version").output().is_err() {
            return Ok(());
        }
        let st_bai = dir.join("samtools.bai");
        let status = Command::new("samtools")
            .args(["index", "-b", "-o"])
            .arg(&st_bai)
            .arg(bam_p)
            .status()?;
        assert!(status.success(), "samtools index -b failed");
        let want = parse_bai(&std::fs::read(&st_bai)?);
        assert_eq!(parsed.n_no_coor, want.n_no_coor);
        for tid in 0..3 {
            assert_eq!(parsed.refs[tid].1, want.refs[tid].1, "lidx tid={tid}");
            assert_eq!(parsed.refs[tid].0, want.refs[tid].0, "bins tid={tid}");
        }
        let idxstats = Command::new("samtools")
            .args(["idxstats"])
            .arg(bam_p)
            .output()?;
        assert!(idxstats.status.success());
        let txt = String::from_utf8_lossy(&idxstats.stdout);
        for row in [
            "chr1\t240000\t5\t1\n",
            "chr2\t40000\t0\t0\n",
            "chr3\t120000\t1\t1\n",
            "*\t0\t0\t2\n",
        ] {
            assert!(txt.contains(row), "{txt}");
        }
        for reg in [
            "chr1:1-1000",
            "chr1:49000-51000",
            "chr1:119000-121000",
            "chr3:19000-21000",
        ] {
            let view = Command::new("samtools")
                .args(["view"])
                .arg(bam_p)
                .arg(reg)
                .output()?;
            assert!(view.status.success() && !view.stdout.is_empty(), "{reg}");
        }
        Ok(())
    }

    /// The run aligned every read and then failed, without a BAM.
    #[test]
    fn a_contig_too_long_for_a_bai_is_refused_by_name() {
        let contig = |len| FastaContig {
            name: format!("c{len}"),
            seq: vec![0; len],
        };
        assert!(check_contigs(&[contig(1 << 29)]).is_ok());
        let err = check_contigs(&[contig(9), contig((1 << 29) + 1)]).map_err(|e| e.to_string());
        assert!(err.is_err_and(|e| e.contains("contig 'c536870913'")));
    }

    #[test]
    fn sr_sorting_bam_writer_writes_valid_bai_matching_samtools_index() -> io::Result<()> {
        let dir = std::env::temp_dir().join(format!("pulsar_bai_sr_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let (contigs, pairs, mates) = build_sr_bai_fixture();
        let mut bai_list = Vec::new();
        for spill in [2usize, 100] {
            let bam = dir.join(format!("sr_{spill}.bam"));
            let mut w = SortingBamWriter::create(&bam, &contigs, (None, None), spill)
                .map_err(io::Error::other)?
                .with_bai(true);
            for (p, m) in pairs.chunks(2).zip(mates.chunks(2)) {
                w.push(&mut p.to_vec(), m)?;
            }
            w.finish()?;
            bai_list.push(std::fs::read(bai_path(&bam))?);
        }
        assert_eq!(
            bai_list[0], bai_list[1],
            "spilled vs in-memory .bai must match"
        );
        let parsed = parse_bai(&bai_list[0]);
        assert_eq!(parsed.n_no_coor, 2);
        assert!(parsed.refs[1].0.is_empty() && parsed.refs[1].1.is_empty());
        assert_eq!(parsed.refs[0].0.get(&37_450).map(|v| v[1]), Some((5, 1)));
        assert_eq!(parsed.refs[2].0.get(&37_450).map(|v| v[1]), Some((1, 1)));
        assert_samtools_bai_matches(&dir, &dir.join("sr_2.bam"), &parsed)?;
        std::fs::remove_dir_all(&dir)
    }
}
