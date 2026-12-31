//! Bounded-memory coordinate-sorted BAM writer for long reads (external merge sort).
//!
//! Encodes primary, unmapped, and `0x800` supplementary/fusion records directly into BAM v1 binary
//! records, buffers up to `spill_bytes` (default 64 MiB), sorts and spills compressed runs to
//! unlinked scratch files via `SpillRuns`, and k-way merges into `SO:coordinate` BGZF BAM with
//! optional atomic `.bai` generation.
//!
//! Long-read invariants:
//! - `cigar.len() > 65,535`: writes dummy `<k>S<reflen>N` CIGAR and real ops in `CG:B,I`.
//! - Lowercase ASCII `acgt` and RNA `U`/`u` map to `ACGT`, never `N`.
//! - Wide `NM:I` (`u32`) and `AS:i` (`i32`) tags never overflow `u8`/`i16`.
//! - `0x800` supplementary records sort independently by `(tid, pos, read_idx, true)`.

use std::collections::BTreeMap;
use std::io::{self, ErrorKind, Write};
use std::path::{Path, PathBuf};

use pulsar_core::aligner_long::LongReadAlignment;
use pulsar_core::aligner_long_cigar::{cigar_to_string, encode_cigar_op};
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::splicing::{HaplotypeTag, SpliceStrand};

use crate::bai::{BaiBuilder, RecSpan, cigar_ref_len, finish_index};
use crate::bam_merge::{Group, merge_runs_typed};
use crate::bam_write::{
    BgzfPacker, StreamingBamWriter, append_ascii_bam_seq_and_qual, bam_reg2bin,
};
use crate::error::IoError;
use crate::fasta::ContigView;
use crate::ga4gh::extract_rg_id;
use crate::partial_file::OutputFile;
use crate::spill::{GROUPS_PER_WRITE, RunKey, RunWriter, SpillRuns, gzip_member, push_run_entry};

/// Default in-memory encoded BAM record cap before spilling a sorted run (64 MiB).
pub const DEFAULT_LONG_SPILL_BYTES: usize = 64 << 20;
/// Records per BGZF packing group for long reads (keeps merge RAM bounded on 10–100 kb reads).
const LONG_GROUP: usize = 128;

/// Coordinate-sorted long-read BAM writer bounded by `spill_bytes` in RAM.
#[derive(Debug)]
pub struct LongSortingBamWriter {
    out: StreamingBamWriter<OutputFile>,
    bam_path: PathBuf,
    n_refs: usize,
    contig_ids: BTreeMap<String, u8>,
    rg_id: Option<String>,
    spill_bytes: usize,
    bytes: Vec<u8>,
    entries: Vec<(RunKey, usize, usize)>,
    spill: SpillRuns,
    bai: Option<BaiBuilder>,
}

struct LongRunJob {
    bytes: Vec<u8>,
    entries: Vec<(RunKey, usize, usize)>,
}

impl LongSortingBamWriter {
    /// Create `<path>.partial` (or `path` for a special output) and write the `SO:coordinate` BAM header.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_bytes: usize,
    ) -> Result<Self, IoError> {
        Self::create_with_scratch(path, contigs, rg_and_cl, spill_bytes, None)
    }

    /// Like [`Self::create`], routing unlinked sort spill files into `scratch_dir` when set.
    pub fn create_with_scratch<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
        spill_bytes: usize,
        scratch_dir: Option<&Path>,
    ) -> Result<Self, IoError> {
        let out = OutputFile::create(path, true)
            .and_then(|w| StreamingBamWriter::new(w, contigs, rg_and_cl))
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        let contig_ids = contigs
            .iter()
            .enumerate()
            .filter_map(|(i, c)| {
                u8::try_from(i)
                    .ok()
                    .map(|id| (c.contig_name().to_owned(), id))
            })
            .collect();
        Ok(Self {
            out,
            bam_path: path.to_path_buf(),
            n_refs: contigs.len(),
            contig_ids,
            rg_id: rg_and_cl.0.and_then(extract_rg_id),
            spill_bytes: spill_bytes.max(4_096),
            bytes: Vec::new(),
            entries: Vec::new(),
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

    /// Contig-name to `tid` (`u8`) lookup table for encoding `0x800` supplementary records.
    #[must_use]
    pub const fn contig_ids(&self) -> &BTreeMap<String, u8> {
        &self.contig_ids
    }

    /// Extracted `@RG` ID (if any).
    #[must_use]
    pub fn rg_id(&self) -> Option<&str> {
        self.rg_id.as_deref()
    }

    /// Append one already-encoded BAM record with its coordinate sort key, spilling when full.
    pub fn push_encoded(&mut self, key: RunKey, rec: &[u8]) -> io::Result<()> {
        let start = self.bytes.len();
        self.bytes.extend_from_slice(rec);
        self.entries.push((key, start, self.bytes.len()));
        if self.bytes.len() >= self.spill_bytes {
            self.spill_run(true)?;
        }
        Ok(())
    }

    /// Coordinate-sort/merge every record, emit `BGZF_EOF`, publish the BAM, and optionally `.bai`.
    pub fn finish(mut self) -> io::Result<Option<(String, u64)>> {
        if self.spill.is_empty() {
            self.write_in_memory()?;
        } else {
            self.spill_run(false)?;
            self.spill.wait()?;
            let want_bai = self.bai.is_some();
            let (out, bai) = (&mut self.out, &mut self.bai);
            merge_runs_typed(
                &self.spill,
                LONG_GROUP,
                |g| compress_long_group(g, want_bai),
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

    fn write_in_memory(&mut self) -> io::Result<()> {
        self.entries.par_sort_unstable_by_key(|e| e.0);
        let want_bai = self.bai.is_some();
        for sup in self.entries.chunks(LONG_GROUP * GROUPS_PER_WRITE) {
            let packed = sup
                .par_chunks(LONG_GROUP)
                .map(|c| {
                    let mut p = BgzfPacker::new(want_bai);
                    for &(_, s, e) in c {
                        p.push(&self.bytes[s..e])?;
                    }
                    p.finish_indexed()
                })
                .collect::<io::Result<Vec<_>>>()?;
            for (blocks, spans) in packed {
                let base = self.out.bytes_written();
                self.out.write_raw(&blocks)?;
                if let Some(idx) = self.bai.as_mut() {
                    idx.push_group(base, &spans)?;
                }
            }
        }
        Ok(())
    }

    fn spill_run(&mut self, background: bool) -> io::Result<()> {
        if self.entries.is_empty() {
            return Ok(());
        }
        self.spill.wait()?;
        let job = LongRunJob {
            bytes: std::mem::take(&mut self.bytes),
            entries: std::mem::take(&mut self.entries),
        };
        self.spill.spill(background, move |w| job.write(w))
    }
}

impl LongRunJob {
    fn write(mut self, w: &mut RunWriter) -> io::Result<()> {
        self.entries.par_sort_unstable_by_key(|e| e.0);
        for sup in self.entries.chunks(LONG_GROUP * GROUPS_PER_WRITE) {
            for gz in sup
                .par_chunks(LONG_GROUP)
                .map(|c| encode_long_run_group(c, &self.bytes))
                .collect::<io::Result<Vec<_>>>()?
            {
                w.write_all(&gz)?;
            }
        }
        Ok(())
    }
}

fn encode_long_run_group(entries: &[(RunKey, usize, usize)], bytes: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    for &(key, s, e) in entries {
        push_run_entry(&mut out, key, &bytes[s..e])?;
    }
    gzip_member(&out)
}

fn compress_long_group(g: &Group, want_bai: bool) -> io::Result<(Vec<u8>, Vec<RecSpan>)> {
    let mut packer = BgzfPacker::new(want_bai);
    g.records().try_for_each(|r| packer.push(r))?;
    packer.finish_indexed()
}

/// Encode a primary (or unmapped) long-read BAM record into `out` and return its sort key.
pub fn encode_long_primary_record(
    out: &mut Vec<u8>,
    (qname, seq, qual): (&str, &[u8], &[u8]),
    aln: Option<&LongReadAlignment>,
    (sa_tag, rg_id): (Option<&str>, Option<&str>),
    read_idx: u64,
) -> io::Result<RunKey> {
    out.clear();
    let Some(a) = aln.filter(|a| !a.spans.is_empty()) else {
        let is_rc = aln.is_some_and(|a| a.is_rc);
        let mut aux = Vec::with_capacity(16);
        if aln.is_none() {
            aux.extend_from_slice(&[b'N', b'H', b'C', 0]);
        }
        append_rg_tag(&mut aux, rg_id);
        let hdr = (-1, -1, 0u8, 4680u16, 0x0004u16);
        write_bam_record_bytes(out, (qname, &aux), hdr, &[], (seq, qual, is_rc))?;
        return Ok((u8::MAX, u32::MAX, read_idx, false));
    };
    let l_seq = u32::try_from(seq.len()).map_err(io::Error::other)?;
    let rlen = cigar_ref_len(&a.cigar);
    let bin = bam_reg2bin(a.start, a.start.saturating_add(rlen.max(1)));
    let flag = (u16::from(a.is_rc) << 4) | (u16::from(a.is_secondary) << 8);
    let pos = i32::try_from(a.start).map_err(io::Error::other)?;
    let long_cigar = a.cigar.len() > usize::from(u16::MAX);
    let dummy = dummy_cigar(l_seq, rlen);
    let cigar_slice = if long_cigar { &dummy[..] } else { &a.cigar };
    let mut aux = Vec::with_capacity(64 + usize::from(long_cigar) * (a.cigar.len() * 4 + 8));
    append_long_aux_tags(&mut aux, a, sa_tag, rg_id);
    if long_cigar {
        append_cg_tag(&mut aux, &a.cigar)?;
    }
    let hdr = (i32::from(a.chrom_id), pos, a.mapq, bin, flag);
    write_bam_record_bytes(out, (qname, &aux), hdr, cigar_slice, (seq, qual, a.is_rc))?;
    Ok((a.chrom_id, a.start, read_idx, false))
}

/// Encode a `0x800` supplementary fusion record from `sa_tag` into `out`, returning its own
/// coordinate-sorted key (`Ok(None)` if `sa_tag` is malformed or references an unknown contig).
pub fn encode_long_supp_record(
    out: &mut Vec<u8>,
    (qname, primary, sa_tag): (&str, &LongReadAlignment, &str),
    (contig_names, contig_ids): (&[&str], &BTreeMap<String, u8>),
    rg_id: Option<&str>,
    read_idx: u64,
) -> io::Result<Option<RunKey>> {
    out.clear();
    let Some(sa) = sa_tag
        .strip_prefix("SA:Z:")
        .map(|s| s.trim_end_matches(';'))
    else {
        return Ok(None);
    };
    let fields: Vec<&str> = sa.split(',').collect();
    let &[chr_b, pos_s, strand_b, cig_s, mq_s, nm_s] = fields.as_slice() else {
        return Ok(None);
    };
    let (Some(&tid_b), Ok(pos_1b), Ok(mapq_b), Some(cigar_b), Ok(nm_b)) = (
        contig_ids.get(chr_b),
        pos_s.parse::<u32>(),
        mq_s.parse::<u8>(),
        parse_sam_cigar(cig_s),
        nm_s.parse::<u32>(),
    ) else {
        return Ok(None);
    };
    let pos_0b = pos_1b.saturating_sub(1);
    let rlen = cigar_ref_len(&cigar_b);
    let bin = bam_reg2bin(pos_0b, pos_0b.saturating_add(rlen.max(1)));
    let flag = 0x0800u16 | (u16::from(strand_b == "-") << 4);
    let long_cigar = cigar_b.len() > usize::from(u16::MAX);
    let dummy = dummy_cigar(0, rlen);
    let cigar_slice = if long_cigar { &dummy[..] } else { &cigar_b };
    let rname_p = contig_names
        .get(usize::from(primary.chrom_id))
        .copied()
        .unwrap_or("*");
    let p_strand = ['+', '-'][usize::from(primary.is_rc)];
    let recip = format!(
        "{rname_p},{},{p_strand},{},{},{};",
        primary.start + 1,
        cigar_to_string(&primary.cigar),
        primary.mapq,
        primary.nm
    );
    let mut aux = Vec::with_capacity(recip.len() + 32);
    aux.extend_from_slice(b"NMI");
    aux.extend_from_slice(&nm_b.to_le_bytes());
    aux.extend_from_slice(b"SAZ");
    aux.extend_from_slice(recip.as_bytes());
    aux.push(0);
    append_rg_tag(&mut aux, rg_id);
    if long_cigar {
        append_cg_tag(&mut aux, &cigar_b)?;
    }
    let pos_i = i32::try_from(pos_0b).map_err(io::Error::other)?;
    let hdr = (i32::from(tid_b), pos_i, mapq_b, bin, flag);
    write_bam_record_bytes(out, (qname, &aux), hdr, cigar_slice, (&[], &[], false))?;
    Ok(Some((tid_b, pos_0b, read_idx, true)))
}

const fn dummy_cigar(l_seq: u32, ref_len: u32) -> [u32; 2] {
    [encode_cigar_op(l_seq, 4), encode_cigar_op(ref_len, 3)]
}

fn append_cg_tag(aux: &mut Vec<u8>, cigar: &[u32]) -> io::Result<()> {
    let n = u32::try_from(cigar.len()).map_err(io::Error::other)?;
    aux.extend_from_slice(b"CGBI");
    aux.extend_from_slice(&n.to_le_bytes());
    for &w in cigar {
        aux.extend_from_slice(&w.to_le_bytes());
    }
    Ok(())
}

fn append_rg_tag(aux: &mut Vec<u8>, rg_id: Option<&str>) {
    if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
        aux.extend_from_slice(b"RGZ");
        aux.extend_from_slice(id.as_bytes());
        aux.push(0);
    }
}

fn append_long_aux_tags(
    aux: &mut Vec<u8>,
    a: &LongReadAlignment,
    sa_tag: Option<&str>,
    rg_id: Option<&str>,
) {
    // Wide NM:I (u32) and AS:i (i32) never overflow on long reads.
    aux.extend_from_slice(b"NMI");
    aux.extend_from_slice(&a.nm.to_le_bytes());
    aux.extend_from_slice(b"ASi");
    aux.extend_from_slice(&a.dp_score.to_le_bytes());
    let xs = a
        .junctions
        .iter()
        .find_map(|j| match j.strand {
            SpliceStrand::Forward => Some(b'+'),
            SpliceStrand::Reverse => Some(b'-'),
            _ => None,
        })
        .unwrap_or((*b"+-")[usize::from(a.is_rc)]);
    let tp = if a.is_secondary { b'S' } else { b'P' };
    aux.extend_from_slice(&[
        b'X',
        b'S',
        b'A',
        xs,
        b'N',
        b'H',
        b'C',
        a.num_hits.max(1),
        b'H',
        b'I',
        b'C',
        1,
        b't',
        b'p',
        b'A',
        tp,
    ]);
    let hp: u8 = match a.haplotype {
        HaplotypeTag::AltH1 => 1,
        HaplotypeTag::RefH2 => 2,
        HaplotypeTag::Unknown => 0,
    };
    if hp > 0 {
        aux.extend_from_slice(&[b'H', b'P', b'C', hp]);
        if a.phase_set > 0 {
            aux.extend_from_slice(b"PSI");
            aux.extend_from_slice(&a.phase_set.to_le_bytes());
        }
    }
    if let Some(sa) = sa_tag {
        let val = sa.strip_prefix("SA:Z:").unwrap_or(sa);
        aux.extend_from_slice(b"SAZ");
        aux.extend_from_slice(val.as_bytes());
        aux.push(0);
    }
    append_rg_tag(aux, rg_id);
}

fn write_bam_record_bytes(
    buf: &mut Vec<u8>,
    (qname, aux): (&str, &[u8]),
    (ref_id, pos, mapq, bin, flag): (i32, i32, u8, u16, u16),
    cigar: &[u32],
    (seq, qual, is_rc): (&[u8], &[u8], bool),
) -> io::Result<()> {
    let q_bytes = &qname.as_bytes()[..qname.len().min(254)];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 254")]
    let l_rn = (q_bytes.len() + 1) as u8;
    let n_cigar = u16::try_from(cigar.len()).map_err(io::Error::other)?;
    let l_seq = u32::try_from(seq.len()).map_err(io::Error::other)?;
    let seq_b = (seq.len() + 1) >> 1;
    let bsz = 32 + usize::from(l_rn) + cigar.len() * 4 + seq_b + seq.len() + aux.len();
    let bsz_u32 = u32::try_from(bsz)
        .map_err(|_| io::Error::new(ErrorKind::InvalidInput, "BAM record > 4 GiB"))?;
    let w2 = u32::from(l_rn) | (u32::from(mapq) << 8) | (u32::from(bin) << 16);
    let w3 = u32::from(n_cigar) | (u32::from(flag) << 16);
    let neg1 = (-1i32).cast_unsigned();
    let words = [
        ref_id.cast_unsigned(),
        pos.cast_unsigned(),
        w2,
        w3,
        l_seq,
        neg1,
        neg1,
        0u32,
    ];
    buf.reserve(4 + bsz);
    buf.extend_from_slice(&bsz_u32.to_le_bytes());
    for w in words {
        buf.extend_from_slice(&w.to_le_bytes());
    }
    buf.extend_from_slice(q_bytes);
    buf.push(0);
    for &c in cigar {
        buf.extend_from_slice(&c.to_le_bytes());
    }
    if !seq.is_empty() {
        append_ascii_bam_seq_and_qual(buf, seq, qual, is_rc);
    }
    buf.extend_from_slice(aux);
    Ok(())
}

fn parse_sam_cigar(s: &str) -> Option<Vec<u32>> {
    if s == "*" || s.is_empty() {
        return Some(Vec::new());
    }
    let (mut out, mut len) = (Vec::new(), 0u32);
    for b in s.bytes() {
        if b.is_ascii_digit() {
            len = len.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
            continue;
        }
        let op = match b {
            b'M' => 0,
            b'I' => 1,
            b'D' => 2,
            b'N' => 3,
            b'S' => 4,
            b'H' => 5,
            b'P' => 6,
            b'=' => 7,
            b'X' => 8,
            _ => return None,
        };
        if len == 0 {
            return None;
        }
        out.push(encode_cigar_op(len, op));
        len = 0;
    }
    (len == 0).then_some(out)
}

#[cfg(test)]
#[path = "bam_sort_long_tests.rs"]
mod tests;
