//! Minimal pure-Rust binary BAM v1 reader and writer for `STAR` and `FRASER 2.0` validation.
//! Decompresses BGZF streams and groups primary mates by `(qname, chrom_id)`.
// loc-allow: minimal binary BAM reader, writer, and coordinate sorting

use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::Path;

use flate2::{Compress, Compression, Crc, FlushCompress, Status, read::MultiGzDecoder};
use pulsar_core::aligner::MateAlignment;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

use crate::error::IoError;
use crate::fasta::ContigView;
use crate::fastq::FastqPair;
use crate::ga4gh::{extract_rg_id, format_sam_header_with_rg_and_cl};
use crate::retry_io::RetryIo;

/// The two mates of one fragment (`None` = unmapped).
pub type MatePair = (Option<MateAlignment>, Option<MateAlignment>);

/// Mandatory 28-byte RFC 1952 `BGZF` end-of-file marker required by `samtools`.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Summary of primary alignments and deduplicated paired-end fragments parsed from a BAM.
#[derive(Debug, Default)]
pub struct BamFragmentSummary {
    pub ref_names: Vec<String>,
    pub primary_records: usize,
    pub fragments: Vec<FragmentObservation>,
    pub fragment_qnames: Vec<String>,
    pub frag_loci_by_qname: FxHashMap<String, (u8, u32, u32)>,
}

impl BamFragmentSummary {
    pub(crate) fn from_maps(
        ref_names: Vec<String>,
        primary_records: usize,
        grouped: FxHashMap<(String, u8), FragmentObservation>,
        frag_loci_by_qname: FxHashMap<String, (u8, u32, u32)>,
    ) -> Self {
        let mut items: Vec<_> = grouped.into_iter().collect();
        items.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let (fragment_qnames, fragments) = items.into_iter().map(|((q, _), v)| (q, v)).unzip();
        Self {
            ref_names,
            primary_records,
            fragments,
            fragment_qnames,
            frag_loci_by_qname,
        }
    }
}

fn bad_bam(msg: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}

const STAR_MAX_D_LEN: u32 = 20;

/// Read all primary alignments (`(flag & 0x904) == 0`) from a BAM file and group mates by `(qname, chrom_id)`.
pub fn read_bam_fragments(
    path: &Path,
    max_indel_bridge: u32,
) -> Result<BamFragmentSummary, IoError> {
    let p = path.to_path_buf();
    read_bam_inner(path, max_indel_bridge).map_err(|source| {
        if source.kind() == ErrorKind::InvalidData {
            IoError::Parse {
                path: p,
                detail: source.to_string(),
            }
        } else {
            IoError::File { path: p, source }
        }
    })
}

fn read_bam_inner(path: &Path, max_indel_bridge: u32) -> io::Result<BamFragmentSummary> {
    let mut rdr = BufReader::with_capacity(128 * 1024, MultiGzDecoder::new(File::open(path)?));
    let hdr = read_bam_header(&mut rdr)?;
    let (mut names, mut remap) = if hdr.len() < usize::from(u8::MAX) {
        (hdr.clone(), Vec::new())
    } else {
        (Vec::new(), vec![None; hdr.len()])
    };
    let (mut primary, mut grouped, mut loci) = (0usize, FxHashMap::default(), FxHashMap::default());
    let mut buf = Vec::with_capacity(1_024);
    while read_next_record_bytes(&mut rdr, &mut buf)? {
        if let Some((r_idx, qname, mut obs)) = decode_primary_bam_record(&buf, max_indel_bridge)
            && let Some(cid) = resolve_chrom_id(r_idx, &hdr, &mut names, &mut remap)?
        {
            obs.chrom_id = cid;
            primary += 1;
            record_mate_observation(&qname, obs, &mut grouped, &mut loci);
        }
    }
    Ok(BamFragmentSummary::from_maps(names, primary, grouped, loci))
}

fn resolve_chrom_id(
    r_idx: usize,
    hdr: &[String],
    names: &mut Vec<String>,
    remap: &mut [Option<u8>],
) -> io::Result<Option<u8>> {
    let Some(name) = hdr.get(r_idx) else {
        return Ok(None);
    };
    if remap.is_empty() {
        return Ok(u8::try_from(r_idx).ok().filter(|&id| id < u8::MAX));
    }
    if let Some(id) = remap[r_idx] {
        return Ok(Some(id));
    }
    let next_id = u8::try_from(names.len())
        .ok()
        .filter(|&id| id < u8::MAX)
        .ok_or_else(|| {
            bad_bam("BAM uses >255 contigs with reads (PULSAR supports 255); filter to primary contigs first")
        })?;
    remap[r_idx] = Some(next_id);
    names.push(name.clone());
    Ok(Some(next_id))
}

pub(crate) fn record_mate_observation(
    qname: &str,
    obs: FragmentObservation,
    grouped: &mut FxHashMap<(String, u8), FragmentObservation>,
    loci: &mut FxHashMap<String, (u8, u32, u32)>,
) {
    if let Some((first, last)) = obs.spans.first().zip(obs.spans.last()) {
        loci.entry(qname.to_owned())
            .and_modify(|loc| {
                if loc.0 == obs.chrom_id {
                    (loc.1, loc.2) = (loc.1.min(first.start), loc.2.max(last.end));
                }
            })
            .or_insert((obs.chrom_id, first.start, last.end));
    }
    let e = grouped
        .entry((qname.to_owned(), obs.chrom_id))
        .or_insert_with(|| FragmentObservation {
            chrom_id: obs.chrom_id,
            haplotype: HaplotypeTag::Unknown,
            spans: Vec::new(),
            junctions: Vec::new(),
        });
    if obs.haplotype == HaplotypeTag::AltH1
        || (e.haplotype == HaplotypeTag::Unknown && obs.haplotype == HaplotypeTag::RefH2)
    {
        e.haplotype = obs.haplotype;
    }
    e.spans.extend(obs.spans);
    e.junctions.extend(obs.junctions);
}

fn read_bam_header(rdr: &mut impl Read) -> io::Result<Vec<String>> {
    let mut magic = [0u8; 4];
    rdr.read_exact(&mut magic)?;
    let l_text = (magic == *b"BAM\x01")
        .then(|| read_u32_le(rdr))
        .ok_or_else(|| bad_bam("invalid BAM\\1 magic header"))?? as usize;
    if l_text > 64 * 1024 * 1024 {
        return Err(bad_bam("BAM header l_text > 64 MiB"));
    }
    rdr.read_exact(&mut vec![0u8; l_text])?;
    let n_ref = read_u32_le(rdr)? as usize;
    if n_ref > 1_000_000 {
        return Err(bad_bam("BAM header n_ref > 1,000,000"));
    }
    (0..n_ref)
        .map(|_| {
            let l_name = read_u32_le(rdr)? as usize;
            if !(1..=65_536).contains(&l_name) {
                return Err(bad_bam("invalid BAM reference l_name"));
            }
            let mut b = vec![0u8; l_name];
            rdr.read_exact(&mut b).and_then(|()| read_u32_le(rdr))?;
            Ok(String::from_utf8_lossy(b.strip_suffix(&[0]).unwrap_or(&b)).into_owned())
        })
        .collect()
}

fn read_next_record_bytes(rdr: &mut impl Read, buf: &mut Vec<u8>) -> io::Result<bool> {
    let (mut sz, mut n) = ([0u8; 4], 0usize);
    while n < 4 {
        match rdr.read(&mut sz[n..]) {
            Ok(0) if n == 0 => return Ok(false),
            Ok(0) => return Err(bad_bam("truncated BAM block_size at EOF")),
            Ok(k) => n += k,
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    let bsz = u32::from_le_bytes(sz) as usize;
    if (32..=16 * 1024 * 1024).contains(&bsz) {
        buf.resize(bsz, 0);
        rdr.read_exact(buf).map(|()| true)
    } else {
        Err(bad_bam("BAM record block_size out of range"))
    }
}

fn decode_primary_bam_record(
    rec: &[u8],
    max_bridge: u32,
) -> Option<(usize, String, FragmentObservation)> {
    if rec.len() < 32 {
        return None;
    }
    let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
    let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
    let l_rn = usize::from(rec[8]);
    let n_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let flag = u16::from_le_bytes([rec[14], rec[15]]);
    let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
    let (Ok(ref_idx), Ok(pos_u32)) = (usize::try_from(ref_id), u32::try_from(pos)) else {
        return None;
    };
    let (c_off, c_end) = (32 + l_rn, (32 + l_rn).checked_add(4 * n_op)?);
    let aux_off = c_end.checked_add(l_seq.div_ceil(2))?.checked_add(l_seq)?;
    if (flag & 0x0F04) != 0 || l_rn == 0 || n_op == 0 || aux_off > rec.len() {
        return None;
    }
    let q_raw = &rec[32..c_off];
    let qname = String::from_utf8_lossy(q_raw.strip_suffix(&[0]).unwrap_or(q_raw)).into_owned();
    let (strand, haplotype) = parse_bam_aux_tags(&rec[aux_off..]);
    let core = &rec[c_off..c_end];
    let cg = is_cg_placeholder(core, l_seq).then(|| cg_tag_cigar(&rec[aux_off..]));
    let cigar = cg.flatten().unwrap_or(core);
    let (spans, junctions) = decode_cigar_blocks(cigar, pos_u32, max_bridge, strand);
    Some((
        ref_idx,
        qname,
        FragmentObservation {
            chrom_id: 0,
            haplotype,
            spans,
            junctions,
        },
    ))
}

fn parse_bam_aux_tags(mut aux: &[u8]) -> (SpliceStrand, HaplotypeTag) {
    let (mut strand, mut hap) = (SpliceStrand::Unknown, HaplotypeTag::Unknown);
    while let Some((&[t0, t1, ty], rest)) = aux.split_first_chunk::<3>() {
        let Some(n) = aux_val_len(ty, rest) else {
            break;
        };
        let val = &rest[..n];
        if [t0, t1] == *b"XS" && n == 1 && matches!(val[0], b'+' | b'-') {
            strand = if val[0] == b'+' {
                SpliceStrand::Forward
            } else {
                SpliceStrand::Reverse
            };
        } else if [t0, t1] == *b"HP"
            && matches!(ty, b'c' | b'C' | b's' | b'S' | b'i' | b'I')
            && val[1..].iter().all(|&b| b == 0)
            && matches!(val[0], 1 | 2)
        {
            hap = if val[0] == 1 {
                HaplotypeTag::AltH1
            } else {
                HaplotypeTag::RefH2
            };
        }
        aux = &rest[n..];
    }
    (strand, hap)
}

/// `SAMv1` 4.2.2: the core CIGAR is the 2-op `<l_seq>S<rlen>N` placeholder that defers to `CG`.
fn is_cg_placeholder(core: &[u8], l_seq: usize) -> bool {
    let &[a0, a1, a2, a3, b0, _, _, _] = core else {
        return false;
    };
    let op0 = u32::from_le_bytes([a0, a1, a2, a3]);
    op0 & 0xF == 4 && (op0 >> 4) as usize == l_seq && b0 & 0xF == 3
}

/// Raw CIGAR ops from a `CG:B,I` (or signed `CG:B,i`, negatives rejected) tag (`SAMv1` 4.2.2:
/// CIGARs with more than 65535 ops live there, behind a `<qlen>S<rlen>N` placeholder).
fn cg_tag_cigar(mut aux: &[u8]) -> Option<&[u8]> {
    while let Some((&[t0, t1, ty], rest)) = aux.split_first_chunk::<3>() {
        let n = aux_val_len(ty, rest)?;
        if [t0, t1] == *b"CG" && ty == b'B' && matches!(rest.first(), Some(b'I' | b'i')) {
            let ops = &rest[5..n];
            let negative =
                rest[0] == b'i' && ops.as_chunks::<4>().0.iter().any(|w| w[3] & 0x80 != 0);
            return (!negative).then_some(ops);
        }
        aux = &rest[n..];
    }
    None
}

fn aux_val_len(ty: u8, bytes: &[u8]) -> Option<usize> {
    let n = match ty {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' => bytes.iter().position(|&b| b == 0)? + 1,
        b'B' => {
            let (&[sub, c0, c1, c2, c3], _) = bytes.split_first_chunk::<5>()?;
            let elem = matches!(sub, b'c' | b'C' | b's' | b'S' | b'i' | b'I' | b'f')
                .then(|| aux_val_len(sub, &[0; 4]))??;
            5usize
                .checked_add((u32::from_le_bytes([c0, c1, c2, c3]) as usize).checked_mul(elem)?)?
        }
        _ => return None,
    };
    (n <= bytes.len()).then_some(n)
}

fn flush_cigar_span(
    (rc, bs, bm, strand): (u32, u32, u32, SpliceStrand),
    spans: &mut Vec<AlignedSpan>,
    pending: &mut Vec<(u32, u32, u16)>,
    junctions: &mut Vec<CandidateJunction>,
) {
    if bm > 0 && rc > bs {
        let m16 = u16::try_from(bm).unwrap_or(u16::MAX);
        spans.push(AlignedSpan::new(bs, rc, m16));
        for (d, a, la) in pending.drain(..) {
            junctions.push(CandidateJunction::new(d, a, la, m16, strand));
        }
    }
}

fn decode_cigar_blocks(
    cigar_bytes: &[u8],
    start_pos: u32,
    max_indel_bridge: u32,
    strand: SpliceStrand,
) -> (Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let (mut s, mut p, mut j) = (Vec::new(), Vec::new(), Vec::new());
    let (mut rc, mut bs, mut bm) = (start_pos, start_pos, 0u32);
    for &chunk in cigar_bytes.as_chunks::<4>().0 {
        let raw = u32::from_le_bytes(chunk);
        let (op, len) = (raw & 0xF, raw >> 4);
        match op {
            0 | 7 | 8 => {
                bs = if bm == 0 { rc } else { bs };
                (rc, bm) = (rc.saturating_add(len), bm.saturating_add(len));
            }
            2 if bm > 0 && max_indel_bridge > 0 && len <= max_indel_bridge.max(STAR_MAX_D_LEN) => {
                rc = rc.saturating_add(len);
            }
            2 | 3 => {
                let next_rc = rc.saturating_add(len);
                flush_cigar_span((rc, bs, bm, strand), &mut s, &mut p, &mut j);
                if op == 3 && len > 0 {
                    p.push((rc, next_rc, u16::try_from(bm).unwrap_or(u16::MAX)));
                }
                (rc, bs, bm) = (next_rc, next_rc, 0);
            }
            _ => {}
        }
    }
    flush_cigar_span((rc, bs, bm, strand), &mut s, &mut p, &mut j);
    (s, j)
}

fn read_u32_le(rdr: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    rdr.read_exact(&mut b).map(|()| u32::from_le_bytes(b))
}

thread_local! {
    static BGZF_COMPRESS: RefCell<Compress> =
        RefCell::new(Compress::new(Compression::default(), false));
}

fn deflate_into(uncompressed: &[u8], blk: &mut Vec<u8>) -> io::Result<()> {
    BGZF_COMPRESS.with(|cell| {
        let mut comp = cell.borrow_mut();
        comp.reset();
        loop {
            let off = usize::try_from(comp.total_in()).unwrap_or(uncompressed.len());
            let prev_len = blk.len();
            match comp
                .compress_vec(&uncompressed[off..], blk, FlushCompress::Finish)
                .map_err(io::Error::other)?
            {
                Status::StreamEnd => return Ok(()),
                Status::Ok | Status::BufError => {
                    let extra = uncompressed.len().saturating_sub(off).max(4_096);
                    let stalled = blk.len() == prev_len
                        && usize::try_from(comp.total_in()).unwrap_or(0) == off;
                    let grow = if stalled {
                        (blk.capacity() - blk.len()).saturating_add(extra)
                    } else {
                        extra
                    };
                    blk.reserve(grow);
                }
            }
        }
    })
}

/// Compress an uncompressed `<= 65,280`-byte slice into a single RFC 1952 `BGZF` block via `zlib-rs`.
pub fn compress_bgzf_block(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
    if uncompressed.len() > 65_280 {
        return Err(io::Error::new(ErrorKind::InvalidInput, "BGZF > 65,280 B"));
    }
    let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 82);
    blk.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00, 0, 0,
    ]);
    deflate_into(uncompressed, &mut blk)?;
    let mut crc = Crc::new();
    crc.update(uncompressed);
    blk.extend_from_slice(&crc.sum().to_le_bytes());
    #[expect(clippy::cast_possible_truncation, reason = "BGZF block <= 65280 B")]
    blk.extend_from_slice(&(uncompressed.len() as u32).to_le_bytes());
    if blk.len() > 65_536 {
        return Err(bad_bam("compressed BGZF block > 65,536 B"));
    }
    #[expect(clippy::cast_possible_truncation, reason = "total BGZF block <= 65536")]
    let bsize = (blk.len() - 1) as u16;
    blk[16..18].copy_from_slice(&bsize.to_le_bytes());
    Ok(blk)
}

/// Streaming `BGZF` BAM writer that emits header blocks, chunked alignment batches, and `BGZF_EOF`.
#[derive(Debug)]
pub struct StreamingBamWriter<W: Write> {
    wtr: W,
    rg_id: Option<String>,
}

impl StreamingBamWriter<BufWriter<RetryIo<File>>> {
    /// Create a buffered streaming BAM file writer and emit the `BGZF`-compressed header.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: Option<(Option<&str>, Option<&str>)>,
    ) -> Result<Self, IoError> {
        Self::create_with(path, contigs, rg_and_cl, |f| {
            Ok(BufWriter::with_capacity(4 << 20, RetryIo::new(f)))
        })
    }
}

impl<W: Write> StreamingBamWriter<W> {
    /// As `create`, writing through `wrap(file)` (e.g. a buffered hashing writer).
    pub fn create_with<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: Option<(Option<&str>, Option<&str>)>,
        wrap: impl FnOnce(File) -> io::Result<W>,
    ) -> Result<Self, IoError> {
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent).map_err(|source| IoError::File {
                path: parent.to_path_buf(),
                source,
            })?;
        }
        File::create(path)
            .and_then(wrap)
            .and_then(|w| Self::new(w, contigs, rg_and_cl.unwrap_or_default()))
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })
    }

    /// Initialize a streaming BAM writer and emit the `BGZF`-compressed `SO:coordinate` header.
    pub fn new<C: ContigView>(
        mut wtr: W,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
    ) -> io::Result<Self> {
        write_bam_header_to_writer(&mut wtr, contigs, rg_and_cl)?;
        Ok(Self {
            wtr,
            rg_id: rg_and_cl.0.and_then(extract_rg_id),
        })
    }

    /// Compress and write a coordinate-sorted chunk of paired-end alignments.
    pub fn write_chunk(
        &mut self,
        pairs: &[FastqPair],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    ) -> io::Result<()> {
        write_bam_records_chunk(&mut self.wtr, pairs, mates, self.rg_id.as_deref())
    }

    /// Write already-compressed `BGZF` blocks (the external-sort merge in `bam_sort`).
    pub(crate) fn write_raw(&mut self, blocks: &[u8]) -> io::Result<()> {
        self.wtr.write_all(blocks)
    }

    /// Emit the mandatory 28-byte `BGZF_EOF` block and flush the underlying writer.
    pub fn finish(mut self) -> io::Result<W> {
        write_bam_eof_block(&mut self.wtr).map(|()| self.wtr)
    }
}

/// Write the `BGZF`-compressed `SO:coordinate` `BAM\1` header and reference dictionary to `wtr`.
pub fn write_bam_header_to_writer<W: Write, C: ContigView>(
    wtr: &mut W,
    contigs: &[C],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> io::Result<()> {
    for slice in encode_bam_header_bytes(contigs, rg_and_cl.0, rg_and_cl.1).chunks(60_000) {
        wtr.write_all(&compress_bgzf_block(slice)?)?;
    }
    Ok(())
}

/// Coordinate-sort a batch of paired-end alignments and write it as `BGZF` BAM blocks to `wtr`.
pub fn write_bam_records_chunk<W: Write>(
    wtr: &mut W,
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_id: Option<&str>,
) -> io::Result<()> {
    let records = chunk_records(pairs, mates);
    for sup in records.chunks(4_096 * 32) {
        for b in sup
            .par_chunks(4_096)
            .map(|c| encode_and_compress_record_chunk(c, pairs, mates, rg_id))
            .collect::<io::Result<Vec<_>>>()?
        {
            wtr.write_all(&b)?;
        }
    }
    Ok(())
}

/// `(pair index, is_r2)` of every BAM record of a batch, in coordinate order.
pub(crate) fn chunk_records(
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Vec<(usize, bool)> {
    let n_pairs = pairs.len().min(mates.len());
    let records = (0..n_pairs).flat_map(|i| {
        let is_pe = !pairs[i].r2.is_unpaired() || mates[i].1.is_some();
        [Some((i, false)), is_pe.then_some((i, true))]
            .into_iter()
            .flatten()
    });
    // Keys are unique (`i`, `is_r2`), so the parallel sort gives the same order as a serial one.
    let mut keyed: Vec<_> = records
        .map(|(i, is_r2)| (record_position(mates, i, is_r2), i, is_r2))
        .collect();
    keyed.par_sort_unstable();
    keyed.into_iter().map(|(_, i, is_r2)| (i, is_r2)).collect()
}

/// Coordinate sort position `(chrom_id, start)` of one record; unmapped pairs sort last.
pub(crate) fn record_position(
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    i: usize,
    is_r2: bool,
) -> (u8, u32) {
    let (a, b) = (mates[i].0.as_ref(), mates[i].1.as_ref());
    let m = if is_r2 { b.or(a) } else { a.or(b) };
    m.map_or((u8::MAX, u32::MAX), |x| (x.chrom_id, x.start_pos()))
}

/// Write the 28-byte RFC 1952 `BGZF_EOF` marker and flush `wtr`.
pub fn write_bam_eof_block<W: Write>(wtr: &mut W) -> io::Result<()> {
    wtr.write_all(&BGZF_EOF).and_then(|()| wtr.flush())
}

/// Write paired-end alignments directly to a coordinate-sorted multi-threaded `zlib-rs` `BGZF` `.bam` file.
pub fn write_paired_bam_file<C: ContigView>(
    path: &Path,
    contigs: &[C],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Result<(), IoError> {
    write_paired_bam_file_with_rg_and_cl(path, contigs, pairs, mates, (None, None))
}

/// Write paired-end alignments to a coordinate-sorted `.bam` file with optional `@RG` and `@PG` headers.
pub fn write_paired_bam_file_with_rg_and_cl<C: ContigView>(
    path: &Path,
    contigs: &[C],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> Result<(), IoError> {
    let mut w = StreamingBamWriter::create(path, contigs, Some(rg_and_cl))?;
    w.write_chunk(pairs, mates)
        .and_then(|()| w.finish().map(drop))
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })
}

fn encode_bam_header_bytes<C: ContigView>(
    contigs: &[C],
    read_group: Option<&str>,
    command_line: Option<&str>,
) -> Vec<u8> {
    let ver = env!("CARGO_PKG_VERSION");
    let text = format_sam_header_with_rg_and_cl(contigs, ver, read_group, command_line)
        .replace("@HD\tVN:1.6\tSO:unsorted", "@HD\tVN:1.6\tSO:coordinate");
    let mut out = Vec::with_capacity(text.len() + contigs.len() * 24 + 16);
    out.extend_from_slice(b"BAM\x01");
    out.extend_from_slice(&u32::try_from(text.len()).unwrap_or(0).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
    out.extend_from_slice(&u32::try_from(contigs.len()).unwrap_or(0).to_le_bytes());
    for c in contigs {
        let (name, slen) = (c.contig_name(), c.contig_seq().len());
        out.extend_from_slice(&u32::try_from(name.len() + 1).unwrap_or(1).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.push(0);
        out.extend_from_slice(&u32::try_from(slen).unwrap_or(0).to_le_bytes());
    }
    out
}

fn encode_and_compress_record_chunk(
    rec_chunk: &[(usize, bool)],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_id: Option<&str>,
) -> io::Result<Vec<u8>> {
    let mut packer = BgzfPacker::default();
    let mut rec = Vec::new();
    for &(i, is_r2) in rec_chunk {
        rec.clear();
        encode_bam_record(&mut rec, (pairs, mates), (i, is_r2), rg_id);
        packer.push(&rec)?;
    }
    packer.finish()
}

/// Append the binary BAM record of mate `is_r2` of pair `i` to `rec`.
pub(crate) fn encode_bam_record(
    rec: &mut Vec<u8>,
    (pairs, mates): (&[FastqPair], &[MatePair]),
    (i, is_r2): (usize, bool),
    rg_id: Option<&str>,
) {
    let (p, (m1, m2)) = (&pairs[i], &mates[i]);
    let (s1, s2) = crate::ga4gh::long_mate_seqs(p);
    let (rq, pair) = if is_r2 {
        ((&p.r2, s2, p.q2.as_slice()), (m2.as_ref(), m1.as_ref()))
    } else {
        ((&p.r1, s1, p.q1.as_slice()), (m1.as_ref(), m2.as_ref()))
    };
    let role = (!p.r2.is_unpaired() || m2.is_some()).then_some(!is_r2);
    append_bam_mate_record(rec, (&p.id, role, rg_id), rq, pair);
}

/// Packs one 4,096-record group into BGZF blocks: a block closes before the record that would
/// push it past 65,280 bytes. In-memory and merged (external-sort) BAM output share this rule,
/// so both give the same bytes.
#[derive(Default)]
pub(crate) struct BgzfPacker {
    raw: Vec<u8>,
    out: Vec<u8>,
}

impl BgzfPacker {
    pub(crate) fn push(&mut self, rec: &[u8]) -> io::Result<()> {
        if !self.raw.is_empty() && self.raw.len() + rec.len() > 65_280 {
            flush_bgzf_blocks(&mut self.out, &self.raw)?;
            self.raw.clear();
        }
        self.raw.extend_from_slice(rec);
        Ok(())
    }

    pub(crate) fn finish(mut self) -> io::Result<Vec<u8>> {
        flush_bgzf_blocks(&mut self.out, &self.raw)?;
        Ok(self.out)
    }
}

/// Compress `raw` as consecutive `<= 65,280`-byte BGZF blocks; one oversized record (a `> ~43 kb`
/// mate) may span several blocks (`SAMv1` 4.1).
fn flush_bgzf_blocks(out: &mut Vec<u8>, raw: &[u8]) -> io::Result<()> {
    for part in raw.chunks(65_280) {
        out.extend_from_slice(&compress_bgzf_block(part)?);
    }
    Ok(())
}

fn append_bam_mate_record(
    buf: &mut Vec<u8>,
    (qname, mate_role, rg_id): (&str, Option<bool>, Option<&str>),
    (read, raw, raw_qual): (&PackedRead2Bit, Option<&[u8]>, &[u8]),
    (this_mate, other_mate): (Option<&MateAlignment>, Option<&MateAlignment>),
) {
    let q_bytes = &qname.as_bytes()[..qname.len().min(254)];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 254")]
    let l_rn = (q_bytes.len() + 1) as u8;
    let r_len = raw.map_or(usize::from(read.len), <[u8]>::len);
    let l_seq = u32::try_from(r_len).unwrap_or(0);
    let (hdr_words, cigar) = compute_bam_core_fields(this_mate, other_mate, mate_role, l_rn, l_seq);
    let is_rc = this_mate.is_some_and(|m| m.is_rc);
    let oriented = if is_rc { read.revcomp() } else { *read };
    let mut aux = Vec::with_capacity(24);
    if let Some(m) = this_mate {
        append_bam_aux_tags(&mut aux, m);
    }
    if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
        aux.extend_from_slice(b"RGZ");
        aux.extend_from_slice(id.as_bytes());
        aux.push(0);
    }
    let seq_b = (r_len + 1) >> 1;
    let bsz = 32 + usize::from(l_rn) + cigar.len() * 4 + seq_b + r_len + aux.len();
    #[expect(clippy::cast_possible_truncation, reason = "record < 64 KiB")]
    buf.extend_from_slice(&(bsz as u32).to_le_bytes());
    buf.extend(hdr_words.into_iter().flat_map(u32::to_le_bytes));
    buf.extend_from_slice(q_bytes);
    buf.push(0);
    buf.extend(cigar.into_iter().flat_map(u32::to_le_bytes));
    if let Some(seq) = raw {
        append_ascii_bam_seq_and_qual(buf, seq, raw_qual, is_rc);
    } else {
        append_packed_bam_seq_and_qual(buf, &oriented, raw_qual, is_rc);
    }
    buf.extend_from_slice(&aux);
}

fn compute_bam_core_fields(
    this_mate: Option<&MateAlignment>,
    other_mate: Option<&MateAlignment>,
    mate_role: Option<bool>,
    l_rn: u8,
    read_len: u32,
) -> ([u32; 8], Vec<u32>) {
    let mut flag: u16 = mate_role.map_or(0x0000, |f| if f { 0x0041 } else { 0x0081 });
    let (mut next_ref, mut next_pos) = if let Some(o) = other_mate {
        flag |= u16::from(o.is_rc) << 5;
        (
            i32::from(o.chrom_id),
            i32::try_from(o.start_pos()).unwrap_or(0),
        )
    } else {
        if mate_role.is_some() {
            flag |= 0x0008;
        }
        (-1, -1)
    };
    let (ref_id, pos, mapq, bin, tlen, cigar) = if let Some(m) = this_mate {
        flag |= u16::from(m.is_rc) << 4;
        let (r, p) = (
            i32::from(m.chrom_id),
            i32::try_from(m.start_pos()).unwrap_or(0),
        );
        if other_mate.is_none() && mate_role.is_some() {
            (next_ref, next_pos) = (r, p);
        }
        let tl = mate_role.map_or(0, |is_first| {
            crate::ga4gh::compute_pair_tlen(m, other_mate, is_first, &mut flag)
        });
        let b = bam_reg2bin(m.start_pos(), m.end_pos().max(m.start_pos() + 1));
        (
            r,
            p,
            m.mapq(),
            b,
            tl,
            crate::ga4gh::encode_mate_cigar_ops(m, read_len),
        )
    } else {
        flag |= 0x0004;
        let b = u32::try_from(next_pos).map_or(4680, |p| bam_reg2bin(p, p + 1));
        (next_ref, next_pos, 0, b, 0, Vec::new())
    };
    #[expect(clippy::cast_possible_truncation, reason = "cigar ops <= 16")]
    let n_cigar = cigar.len() as u16;
    let w2 = u32::from(l_rn) | (u32::from(mapq) << 8) | (u32::from(bin) << 16);
    let w3 = u32::from(n_cigar) | (u32::from(flag) << 16);
    let [r, p, nr, np, tl] = [ref_id, pos, next_ref, next_pos, tlen].map(i32::cast_unsigned);
    ([r, p, w2, w3, read_len, nr, np, tl], cigar)
}

fn append_packed_bam_seq_and_qual(
    buf: &mut Vec<u8>,
    read: &PackedRead2Bit,
    raw_qual: &[u8],
    is_rc: bool,
) {
    let len = usize::from(read.len);
    for i in (0..len).step_by(2) {
        buf.push((bam_nt_code(read, i) << 4) | bam_nt_code(read, i + 1));
    }
    if raw_qual.len() != len {
        buf.extend((0..len).map(|pos| {
            let hq = ((read.hq_mask[pos >> 6] >> (pos & 63)) & 1) != 0;
            if hq { 37 } else { 10 }
        }));
    } else if is_rc {
        buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
    } else {
        buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
    }
}

/// Encode an over-length ASCII mate (`> 192 bp`) as BAM 4-bit `SEQ` nibbles plus Phred `QUAL`.
fn append_ascii_bam_seq_and_qual(buf: &mut Vec<u8>, seq: &[u8], raw_qual: &[u8], is_rc: bool) {
    let code = |b: u8| match b {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    };
    let nts: Vec<u8> = crate::ga4gh::oriented_ascii(seq, is_rc)
        .into_iter()
        .map(code)
        .collect();
    buf.extend(
        nts.chunks(2)
            .map(|c| (c[0] << 4) | c.get(1).copied().unwrap_or(0)),
    );
    if raw_qual.len() != seq.len() {
        buf.extend(core::iter::repeat_n(0xFF, seq.len()));
    } else if is_rc {
        buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
    } else {
        buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
    }
}

#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit index < 4")]
const fn bam_nt_code(r: &PackedRead2Bit, p: usize) -> u8 {
    if p >= r.len as usize {
        0
    } else if ((r.n_mask[p >> 6] >> (p & 63)) & 1) != 0 {
        15
    } else {
        let idx =
            (((r.seq_hi[p >> 6] >> (p & 63)) & 1) << 1) | ((r.seq_lo[p >> 6] >> (p & 63)) & 1);
        [1, 2, 4, 8][idx as usize]
    }
}

fn append_bam_aux_tags(aux: &mut Vec<u8>, m: &MateAlignment) {
    let (nh, nm, [as_lo, as_hi]) = (m.nh.max(1), m.nm(), m.as_score().to_le_bytes());
    aux.extend_from_slice(&[
        b'N', b'H', b'C', nh, b'H', b'I', b'C', 1, b'A', b'S', b'S', as_lo, as_hi, b'N', b'M',
        b'C', nm,
    ]);
    match m.junctions_slice().first().map(|j| j.strand) {
        Some(SpliceStrand::Forward) => aux.extend_from_slice(b"XSA+"),
        Some(SpliceStrand::Reverse) => aux.extend_from_slice(b"XSA-"),
        _ => {}
    }
    if m.hp != 0 {
        aux.extend_from_slice(&[b'H', b'P', b'C', m.hp, b'P', b'S', b'I']);
        aux.extend_from_slice(&m.ps.to_le_bytes());
    }
}

#[expect(clippy::cast_possible_truncation, reason = "BAI bin <= 37449")]
fn bam_reg2bin(beg: u32, end_excl: u32) -> u16 {
    let end = end_excl.saturating_sub(1);
    for &(sh, base) in &[(14, 4681u32), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if (beg >> sh) == (end >> sh) {
            return (base + (beg >> sh)) as u16;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode_bam_header_sort_order() {
        let contigs = vec![crate::fasta::FastaContig {
            name: "chr1".to_string(),
            seq: b"ACGT".to_vec(),
        }];
        let bytes_coord = encode_bam_header_bytes(&contigs, None, None);
        let str_coord = String::from_utf8_lossy(&bytes_coord);
        assert!(str_coord.contains("SO:coordinate") && !str_coord.contains("SO:unsorted"));

        let hdr: Vec<String> = (0..300).map(|i| format!("c{i}")).collect();
        let (mut names, mut remap) = (Vec::new(), vec![None; 300]);
        for i in 0..255 {
            assert_eq!(
                resolve_chrom_id(i, &hdr, &mut names, &mut remap).ok(),
                Some(u8::try_from(i).ok())
            );
        }
        assert!(resolve_chrom_id(255, &hdr, &mut names, &mut remap).is_err());
    }

    #[test]
    fn oversized_unmapped_mate_spans_bgzf_blocks() -> io::Result<()> {
        let seq = vec![b'A'; 50_000];
        let pair = FastqPair {
            id: "long".to_owned(),
            r1: PackedRead2Bit::from_ascii(&[], &[]),
            r2: PackedRead2Bit::from_ascii(b"ACGT", b"IIII"),
            q1: vec![b'I'; seq.len()],
            q2: b"IIII".to_vec(),
            long_seqs: Some(Box::new((seq, b"ACGT".to_vec()))),
        };
        let mut bam = Vec::new();
        write_bam_records_chunk(&mut bam, &[pair], &[(None, None)], None)?;
        let mut rdr = MultiGzDecoder::new(bam.as_slice());
        let mut buf = Vec::new();
        let mut l_seqs = Vec::new();
        while read_next_record_bytes(&mut rdr, &mut buf)? {
            l_seqs.push(u32::from_le_bytes([buf[16], buf[17], buf[18], buf[19]]));
        }
        assert_eq!(l_seqs, vec![50_000, 4]);
        Ok(())
    }

    /// Record whose core CIGAR is the `4S34N` placeholder (or a real `2M2M`) and whose
    /// `CG:B,<sub>` tag holds `2M30N2M` encoded as `cg` raw words.
    fn cg_rec(sub: u8, placeholder: bool, cg: &[u32]) -> Vec<u8> {
        let op = |len: u32, code: u32| ((len << 4) | code).to_le_bytes();
        let mut rec = Vec::new();
        for v in [0i32, 100] {
            rec.extend(v.to_le_bytes());
        }
        rec.extend([2u8, 60, 0, 0]); // l_read_name, mapq, bin
        rec.extend(2u16.to_le_bytes()); // n_cigar_op
        rec.extend(0u16.to_le_bytes()); // flag
        rec.extend(4u32.to_le_bytes()); // l_seq
        for v in [-1i32, -1, 0] {
            rec.extend(v.to_le_bytes());
        }
        rec.extend(b"r\0");
        let core = if placeholder {
            [(4, 4), (34, 3)]
        } else {
            [(2, 0), (2, 0)]
        };
        for (len, code) in core {
            rec.extend(op(len, code));
        }
        rec.extend([0x12, 0x48, 30, 30, 30, 30]); // SEQ + QUAL
        rec.extend(b"CGB");
        rec.push(sub);
        rec.extend(u32::try_from(cg.len()).unwrap_or(0).to_le_bytes());
        for w in cg {
            rec.extend(w.to_le_bytes());
        }
        rec
    }

    const CG_2M30N2M: [u32; 3] = [(2 << 4), (30 << 4) | 3, (2 << 4)];

    /// #351: `CG:B,i` (signed, as htslib also accepts) is read; a negative element is rejected.
    #[test]
    fn decode_reads_signed_cg_subtype_and_rejects_negative_ops() {
        let (_, _, obs) =
            decode_primary_bam_record(&cg_rec(b'i', true, &CG_2M30N2M), 0).expect("record");
        assert_eq!(obs.junctions.len(), 1);
        let neg = [CG_2M30N2M[0], u32::MAX, CG_2M30N2M[2]];
        let (_, _, obs) = decode_primary_bam_record(&cg_rec(b'i', true, &neg), 0).expect("record");
        assert!(
            obs.junctions.is_empty(),
            "negative CG:B,i op must not be decoded"
        );
    }

    /// #351: a stale `CG` tag on a record with a real (non-placeholder) CIGAR is ignored.
    #[test]
    fn decode_ignores_cg_without_placeholder_cigar() {
        let (_, _, obs) =
            decode_primary_bam_record(&cg_rec(b'I', false, &CG_2M30N2M), 0).expect("record");
        assert_eq!(obs.junctions.len(), 0);
        assert_eq!(obs.spans.len(), 1);
    }

    /// `SAMv1` 4.2.2: a CIGAR with more than 65535 ops is stored in `CG:B,I` behind a
    /// `<qlen>S<rlen>N` placeholder (minimap2 / samtools on long reads).
    #[test]
    fn decode_uses_cg_tag_instead_of_placeholder_cigar() {
        let rec = cg_rec(b'I', true, &CG_2M30N2M);
        let (_, _, obs) = decode_primary_bam_record(&rec, 0).expect("record");
        let j: Vec<(u32, u32)> = obs
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(
            j,
            vec![(102, 132)],
            "junction from CG, not the placeholder N"
        );
        assert_eq!(obs.spans.len(), 2);
    }

    /// #332 x `CG:B,I`: a 20,001-op `CG` record (> 65,280 B) split across BGZF blocks by the
    /// writer's block splitter still reads back whole and decodes every junction from `CG`.
    #[test]
    fn cg_record_spanning_bgzf_blocks_decodes_all_junctions() -> io::Result<()> {
        let op = |len: u32, code: u32| ((len << 4) | code).to_le_bytes();
        let (n_jx, l_seq) = (10_000u32, 10_001u32);
        let mut rec = Vec::new();
        for v in [0i32, 100] {
            rec.extend(v.to_le_bytes());
        }
        rec.extend([2u8, 60, 0, 0]);
        rec.extend(2u16.to_le_bytes());
        rec.extend(0u16.to_le_bytes());
        rec.extend(l_seq.to_le_bytes());
        for v in [-1i32, -1, 0] {
            rec.extend(v.to_le_bytes());
        }
        rec.extend(b"r\0");
        rec.extend(op(l_seq, 4));
        rec.extend(op(l_seq + 100 * n_jx, 3));
        rec.extend(vec![0x11; 5_001]);
        rec.extend(vec![30; 10_001]);
        rec.extend(b"CGBI");
        rec.extend((2 * n_jx + 1).to_le_bytes());
        for i in 0..=2 * n_jx {
            rec.extend(if i % 2 == 0 { op(1, 0) } else { op(100, 3) });
        }
        let mut raw = u32::try_from(rec.len())
            .map_err(io::Error::other)?
            .to_le_bytes()
            .to_vec();
        raw.extend_from_slice(&rec);
        assert!(raw.len() > 65_280);
        let mut bgzf = Vec::new();
        flush_bgzf_blocks(&mut bgzf, &raw)?;
        let (mut rdr, mut buf) = (MultiGzDecoder::new(bgzf.as_slice()), Vec::new());
        assert!(read_next_record_bytes(&mut rdr, &mut buf)?);
        assert_eq!(buf, rec);
        let (_, _, obs) = decode_primary_bam_record(&buf, 0).expect("record");
        assert_eq!(obs.junctions.len(), 10_000);
        assert_eq!(
            (obs.junctions[0].donor_pos, obs.junctions[0].acceptor_pos),
            (101, 201)
        );
        Ok(())
    }

    #[test]
    fn compress_bgzf_block_matches_fresh_deflate_encoder_byte_for_byte() -> io::Result<()> {
        use flate2::write::DeflateEncoder;

        fn ref_bgzf(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
            let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 64);
            blk.extend_from_slice(&[
                0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00,
                0, 0,
            ]);
            let mut enc = DeflateEncoder::new(&mut blk, Compression::default());
            enc.write_all(uncompressed).and_then(|()| enc.finish())?;
            let mut crc = Crc::new();
            crc.update(uncompressed);
            blk.extend_from_slice(&crc.sum().to_le_bytes());
            #[expect(clippy::cast_possible_truncation, reason = "BGZF block <= 65280 B")]
            blk.extend_from_slice(&(uncompressed.len() as u32).to_le_bytes());
            #[expect(clippy::cast_possible_truncation, reason = "total BGZF block <= 65536")]
            let bsize = (blk.len() - 1) as u16;
            blk[16..18].copy_from_slice(&bsize.to_le_bytes());
            Ok(blk)
        }

        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut pseudo_random = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    (x >> 56) as u8
                })
                .collect()
        };
        let blocks: Vec<Vec<u8>> = vec![
            Vec::new(),
            b"A".to_vec(),
            b"ACGTACGTACGT".repeat(100),
            (0..32_768).map(|i| b"ACGTN"[i % 5]).collect(),
            b"BAM\x01@HD\tVN:1.6\tSO:coordinate\n".repeat(2_000),
            pseudo_random(1_024),
            pseudo_random(65_280),
            b"ACGT".repeat(16_320),
        ];
        // Run twice consecutively on the same thread to exercise `Compress::reset()` across blocks.
        for round in 0..2 {
            for (idx, payload) in blocks.iter().enumerate() {
                let got = compress_bgzf_block(payload)?;
                let want = ref_bgzf(payload)?;
                assert_eq!(
                    got,
                    want,
                    "round {round} block {idx} (len {})",
                    payload.len()
                );
            }
        }
        Ok(())
    }
}
