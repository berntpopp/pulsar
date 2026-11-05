//! Minimal pure-Rust binary BAM v1 reader and writer for `STAR` and `FRASER 2.0` validation.
//! Decompresses BGZF streams and groups primary mates by `(qname, chrom_id)`.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::Path;

use flate2::{Compression, Crc, read::MultiGzDecoder, write::DeflateEncoder};
use pulsar_core::aligner::MateAlignment;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

use crate::error::IoError;
use crate::fasta::FastaContig;
use crate::fastq::FastqPair;
use crate::ga4gh::{extract_rg_id, format_sam_header_with_rg_and_cl};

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
        let fragments = items.into_iter().map(|(_, v)| v).collect();
        Self {
            ref_names,
            primary_records,
            fragments,
            frag_loci_by_qname,
        }
    }
}

fn bad_bam(msg: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}

const STAR_MAX_D_LEN: u32 = 20;

/// Read all primary alignments (`(flag & 0x904) == 0`) from a BAM file and group mates by `(qname, chrom_id)`.
/// Non-zero `max_indel_bridge` bridges intra-exon `D` deletions up to `max_indel_bridge.max(STAR_MAX_D_LEN)`.
pub fn read_bam_fragments(
    path: &Path,
    max_indel_bridge: u32,
) -> Result<BamFragmentSummary, IoError> {
    let p = path.to_path_buf();
    read_bam_inner(path, max_indel_bridge).map_err(|source| match source.kind() {
        ErrorKind::InvalidData => IoError::Parse {
            path: p,
            detail: source.to_string(),
        },
        _ => IoError::File { path: p, source },
    })
}

fn read_bam_inner(path: &Path, max_indel_bridge: u32) -> io::Result<BamFragmentSummary> {
    let mut rdr = BufReader::with_capacity(128 * 1024, MultiGzDecoder::new(File::open(path)?));
    let ref_names = read_bam_header(&mut rdr)?;
    let mut primary = 0usize;
    let mut grouped = FxHashMap::default();
    let mut loci = FxHashMap::default();
    let mut rec_buf = Vec::with_capacity(1_024);
    while read_next_record_bytes(&mut rdr, &mut rec_buf)? {
        if let Some((qname, obs)) = decode_primary_bam_record(&rec_buf, max_indel_bridge) {
            primary += 1;
            record_mate_observation(&qname, obs, &mut grouped, &mut loci);
        }
    }
    Ok(BamFragmentSummary::from_maps(
        ref_names, primary, grouped, loci,
    ))
}

pub(crate) fn record_mate_observation(
    qname: &str,
    obs: FragmentObservation,
    grouped: &mut FxHashMap<(String, u8), FragmentObservation>,
    loci: &mut FxHashMap<String, (u8, u32, u32)>,
) {
    if let Some(first) = obs.spans.first() {
        let last_end = obs.spans.last().map_or(first.end, |s| s.end);
        if let Some(loc) = loci.get_mut(qname) {
            if loc.0 == obs.chrom_id {
                loc.1 = loc.1.min(first.start);
                loc.2 = loc.2.max(last_end);
            }
        } else {
            loci.insert(qname.to_owned(), (obs.chrom_id, first.start, last_end));
        }
    }
    let entry = grouped
        .entry((qname.to_owned(), obs.chrom_id))
        .or_insert_with(|| FragmentObservation {
            chrom_id: obs.chrom_id,
            haplotype: HaplotypeTag::Unknown,
            spans: Vec::new(),
            junctions: Vec::new(),
        });
    match (entry.haplotype, obs.haplotype) {
        (_, HaplotypeTag::AltH1) | (HaplotypeTag::Unknown, HaplotypeTag::RefH2) => {
            entry.haplotype = obs.haplotype;
        }
        _ => {}
    }
    entry.spans.extend(obs.spans);
    entry.junctions.extend(obs.junctions);
}

fn read_bam_header(rdr: &mut impl Read) -> io::Result<Vec<String>> {
    let mut magic = [0u8; 4];
    rdr.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(bad_bam("invalid BAM\\1 magic header"));
    }
    let l_text = read_u32_le(rdr)? as usize;
    if l_text > 64 * 1024 * 1024 {
        return Err(bad_bam("BAM header l_text > 64 MiB"));
    }
    let mut text = vec![0u8; l_text];
    rdr.read_exact(&mut text)?;
    let n_ref = read_u32_le(rdr)? as usize;
    if n_ref > 1_000_000 {
        return Err(bad_bam("BAM header n_ref > 1,000,000"));
    }
    let mut names = Vec::with_capacity(n_ref.min(65_536));
    for _ in 0..n_ref {
        let l_name = read_u32_le(rdr)? as usize;
        if l_name == 0 || l_name > 65_536 {
            return Err(bad_bam("invalid BAM reference l_name"));
        }
        let mut name_buf = vec![0u8; l_name];
        rdr.read_exact(&mut name_buf)?;
        let _l_ref = read_u32_le(rdr)?;
        if name_buf.last() == Some(&0) {
            name_buf.pop();
        }
        names.push(String::from_utf8_lossy(&name_buf).into_owned());
    }
    Ok(names)
}

fn read_next_record_bytes(rdr: &mut impl Read, buf: &mut Vec<u8>) -> io::Result<bool> {
    let mut sz = [0u8; 4];
    let mut n = 0usize;
    while n < 4 {
        match rdr.read(&mut sz[n..]) {
            Ok(0) if n == 0 => return Ok(false),
            Ok(0) => return Err(bad_bam("truncated BAM block_size at EOF")),
            Ok(k) => n += k,
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    let block_size = u32::from_le_bytes(sz) as usize;
    if !(32..=16 * 1024 * 1024).contains(&block_size) {
        return Err(bad_bam("BAM record block_size out of range"));
    }
    buf.resize(block_size, 0);
    rdr.read_exact(buf)?;
    Ok(true)
}

fn decode_primary_bam_record(rec: &[u8], max_bridge: u32) -> Option<(String, FragmentObservation)> {
    if rec.len() < 32 {
        return None;
    }
    let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
    let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
    let l_rn = usize::from(rec[8]);
    let n_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let flag = u16::from_le_bytes([rec[14], rec[15]]);
    let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
    let (Ok(chrom_id), Ok(pos_u32)) = (u8::try_from(ref_id), u32::try_from(pos)) else {
        return None;
    };
    let (c_off, c_end) = (32 + l_rn, (32 + l_rn).checked_add(4 * n_op)?);
    if (flag & 0x0F04) != 0 || l_rn == 0 || n_op == 0 || c_end > rec.len() {
        return None;
    }
    let q_raw = &rec[32..c_off];
    let qname = String::from_utf8_lossy(q_raw.strip_suffix(&[0]).unwrap_or(q_raw)).into_owned();
    let aux_off = c_end + l_seq.div_ceil(2) + l_seq;
    let (strand, haplotype) = parse_bam_aux_tags(rec.get(aux_off..).unwrap_or(&[]));
    let (spans, junctions) = decode_cigar_blocks(&rec[c_off..c_end], pos_u32, max_bridge, strand);
    let obs = FragmentObservation {
        chrom_id,
        haplotype,
        spans,
        junctions,
    };
    Some((qname, obs))
}

fn parse_bam_aux_tags(mut aux: &[u8]) -> (SpliceStrand, HaplotypeTag) {
    let (mut strand, mut hap) = (SpliceStrand::Unknown, HaplotypeTag::Unknown);
    while let Some((&[t0, t1, ty], rest)) = aux.split_first_chunk::<3>() {
        let Some(n) = aux_val_len(ty, rest) else {
            break;
        };
        let val = &rest[..n];
        if [t0, t1] == *b"XS" && n == 1 {
            if val[0] == b'+' {
                strand = SpliceStrand::Forward;
            } else if val[0] == b'-' {
                strand = SpliceStrand::Reverse;
            }
        } else if [t0, t1] == *b"HP"
            && matches!(ty, b'c' | b'C' | b's' | b'S' | b'i' | b'I')
            && val[1..].iter().all(|&b| b == 0)
        {
            if val[0] == 1 {
                hap = HaplotypeTag::AltH1;
            } else if val[0] == 2 {
                hap = HaplotypeTag::RefH2;
            }
        }
        aux = &rest[n..];
    }
    (strand, hap)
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
    st: (u32, u32, u32, SpliceStrand),
    spans: &mut Vec<AlignedSpan>,
    pending: &mut Vec<(u32, u32, u16)>,
    junctions: &mut Vec<CandidateJunction>,
) {
    let (ref_cursor, blk_start, blk_matched, strand) = st;
    if blk_matched == 0 || ref_cursor <= blk_start {
        return;
    }
    let m16 = u16::try_from(blk_matched).unwrap_or(u16::MAX);
    spans.push(AlignedSpan::new(blk_start, ref_cursor, m16));
    for (d, a, la) in pending.drain(..) {
        junctions.push(CandidateJunction::new(d, a, la, m16, strand));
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
                if bm == 0 {
                    bs = rc;
                }
                rc = rc.saturating_add(len);
                bm = bm.saturating_add(len);
            }
            2 if bm > 0 && max_indel_bridge > 0 && len <= max_indel_bridge.max(STAR_MAX_D_LEN) => {
                rc = rc.saturating_add(len);
            }
            2 | 3 => {
                let la = u16::try_from(bm).unwrap_or(u16::MAX);
                let next_rc = rc.saturating_add(len);
                flush_cigar_span((rc, bs, bm, strand), &mut s, &mut p, &mut j);
                if op == 3 && len > 0 {
                    p.push((rc, next_rc, la));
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
    rdr.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

/// Compress an uncompressed `<= 65,280`-byte slice into a single RFC 1952 `BGZF` block via `zlib-rs`.
pub fn compress_bgzf_block(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
    if uncompressed.len() > 65_280 {
        return Err(io::Error::new(
            ErrorKind::InvalidInput,
            "BGZF uncompressed block > 65,280 B",
        ));
    }
    let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 64);
    blk.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00, 0, 0,
    ]);
    let mut enc = DeflateEncoder::new(&mut blk, Compression::default());
    enc.write_all(uncompressed)?;
    enc.finish()?;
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

/// Write paired-end alignments directly to a coordinate-sorted multi-threaded `zlib-rs` `BGZF` `.bam` file.
pub fn write_paired_bam_file(
    path: &Path,
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Result<(), IoError> {
    write_paired_bam_file_with_rg_and_cl(path, contigs, pairs, mates, (None, None))
}

/// Write paired-end alignments to a coordinate-sorted `.bam` file with optional `@RG` and `@PG` headers.
pub fn write_paired_bam_file_with_rg_and_cl(
    path: &Path,
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> Result<(), IoError> {
    let run = || -> io::Result<()> {
        let mut wtr = BufWriter::with_capacity(4 * 1024 * 1024, File::create(path)?);
        let rg_id = rg_and_cl.0.and_then(extract_rg_id);
        for slice in encode_bam_header_bytes(contigs, rg_and_cl.0, rg_and_cl.1).chunks(60_000) {
            wtr.write_all(&compress_bgzf_block(slice)?)?;
        }
        let n_pairs = pairs.len().min(mates.len());
        let mut records: Vec<(usize, bool)> =
            (0..n_pairs).flat_map(|i| [(i, false), (i, true)]).collect();
        records.sort_unstable_by_key(|&(i, is_r2)| {
            let (a, b) = mates[i];
            let m = if is_r2 { b.or(a) } else { a.or(b) };
            let locus = m.map_or((u8::MAX, u32::MAX), |x| (x.chrom_id, x.start_pos()));
            (locus, i, is_r2)
        });
        for sup in records.chunks(4_096 * 32) {
            let blocks: Vec<_> = sup
                .par_chunks(4_096)
                .map(|c| encode_and_compress_record_chunk(c, pairs, mates, rg_id.as_deref()))
                .collect::<io::Result<_>>()?;
            for b in blocks {
                wtr.write_all(&b)?;
            }
        }
        wtr.write_all(&BGZF_EOF)?;
        wtr.flush()
    };
    run().map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

fn encode_bam_header_bytes(
    contigs: &[FastaContig],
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
        out.extend_from_slice(&u32::try_from(c.name.len() + 1).unwrap_or(1).to_le_bytes());
        out.extend_from_slice(c.name.as_bytes());
        out.push(0);
        out.extend_from_slice(&u32::try_from(c.seq.len()).unwrap_or(0).to_le_bytes());
    }
    out
}

fn encode_and_compress_record_chunk(
    rec_chunk: &[(usize, bool)],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_id: Option<&str>,
) -> io::Result<Vec<u8>> {
    let mut raw = Vec::with_capacity(48 * 1024);
    let mut rec = Vec::with_capacity(512);
    let mut out = Vec::with_capacity(24 * 1024);
    for &(i, is_r2) in rec_chunk {
        let p = &pairs[i];
        let (m1, m2) = &mates[i];
        let (rq, pair) = if is_r2 {
            ((&p.r2, p.q2.as_slice()), (m2.as_ref(), m1.as_ref()))
        } else {
            ((&p.r1, p.q1.as_slice()), (m1.as_ref(), m2.as_ref()))
        };
        rec.clear();
        append_bam_mate_record(&mut rec, (&p.id, !is_r2, rg_id), rq, pair);
        if !raw.is_empty() && raw.len() + rec.len() > 65_280 {
            out.extend_from_slice(&compress_bgzf_block(&raw)?);
            raw.clear();
        }
        raw.extend_from_slice(&rec);
    }
    if !raw.is_empty() {
        out.extend_from_slice(&compress_bgzf_block(&raw)?);
    }
    Ok(out)
}

fn append_bam_mate_record(
    buf: &mut Vec<u8>,
    meta: (&str, bool, Option<&str>),
    rq: (&PackedRead2Bit, &[u8]),
    pair: (Option<&MateAlignment>, Option<&MateAlignment>),
) {
    let (qname, is_first, rg_id) = meta;
    let (read, raw_qual) = rq;
    let (this_mate, other_mate) = pair;
    let q_bytes = &qname.as_bytes()[..qname.len().min(254)];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 254")]
    let l_rn = (q_bytes.len() + 1) as u8;
    let l_seq = u32::from(read.len);
    let (hdr_words, cigar) = compute_bam_core_fields(this_mate, other_mate, is_first, l_rn, l_seq);
    let is_rc = this_mate.is_some_and(|m| m.is_rc);
    let oriented = if is_rc { read.revcomp() } else { *read };
    let mut aux = Vec::with_capacity(24);
    if let Some(m) = this_mate {
        append_bam_aux_tags(&mut aux, m, rg_id);
    }
    let seq_b = (usize::from(read.len) + 1) >> 1;
    let bsz = 32 + usize::from(l_rn) + cigar.len() * 4 + seq_b + usize::from(read.len) + aux.len();
    #[expect(clippy::cast_possible_truncation, reason = "record < 64 KiB")]
    buf.extend_from_slice(&(bsz as u32).to_le_bytes());
    for w in hdr_words {
        buf.extend_from_slice(&w.to_le_bytes());
    }
    buf.extend_from_slice(q_bytes);
    buf.push(0);
    for op in cigar {
        buf.extend_from_slice(&op.to_le_bytes());
    }
    append_packed_bam_seq_and_qual(buf, &oriented, raw_qual, is_rc);
    buf.extend_from_slice(&aux);
}

fn compute_bam_core_fields(
    this_mate: Option<&MateAlignment>,
    other_mate: Option<&MateAlignment>,
    is_first: bool,
    l_rn: u8,
    read_len: u32,
) -> ([u32; 8], Vec<u32>) {
    let mut flag: u16 = if is_first { 0x0041 } else { 0x0081 };
    let (mut next_ref, mut next_pos) = if let Some(o) = other_mate {
        flag |= u16::from(o.is_rc) << 5;
        let op = i32::try_from(o.start_pos()).unwrap_or(0);
        (i32::from(o.chrom_id), op)
    } else {
        flag |= 0x0008;
        (-1, -1)
    };
    let (ref_id, pos, mapq, bin, tlen, cigar) = if let Some(m) = this_mate {
        flag |= u16::from(m.is_rc) << 4;
        let p = i32::try_from(m.start_pos()).unwrap_or(0);
        let r = i32::from(m.chrom_id);
        if other_mate.is_none() {
            (next_ref, next_pos) = (r, p);
        }
        let tl = compute_pair_tlen(m, other_mate, is_first, &mut flag);
        let b = bam_reg2bin(m.start_pos(), m.end_pos().max(m.start_pos() + 1));
        (r, p, m.mapq(), b, tl, encode_mate_cigar_ops(m, read_len))
    } else {
        flag |= 0x0004;
        let b = u32::try_from(next_pos).map_or(4680, |p| bam_reg2bin(p, p + 1));
        (next_ref, next_pos, 0, b, 0, Vec::new())
    };
    #[expect(clippy::cast_possible_truncation, reason = "cigar ops <= 16")]
    let n_cigar = cigar.len() as u16;
    let words = [
        ref_id.cast_unsigned(),
        pos.cast_unsigned(),
        u32::from(l_rn) | (u32::from(mapq) << 8) | (u32::from(bin) << 16),
        u32::from(n_cigar) | (u32::from(flag) << 16),
        read_len,
        next_ref.cast_unsigned(),
        next_pos.cast_unsigned(),
        tlen.cast_unsigned(),
    ];
    (words, cigar)
}

pub(crate) fn compute_pair_tlen(
    m: &MateAlignment,
    other_mate: Option<&MateAlignment>,
    is_first: bool,
    flag: &mut u16,
) -> i32 {
    let Some(o) = other_mate.filter(|o| o.chrom_id == m.chrom_id) else {
        return 0;
    };
    if m.is_proper_pair(o) {
        *flag |= 0x0002;
    }
    let lo = m.start_pos().min(o.start_pos());
    let hi = m.end_pos().max(o.end_pos());
    let span = i32::try_from(hi.saturating_sub(lo)).unwrap_or(0);
    if (m.start_pos(), !is_first) < (o.start_pos(), is_first) {
        span
    } else {
        -span
    }
}

pub(crate) fn encode_mate_cigar_ops(m: &MateAlignment, read_len: u32) -> Vec<u32> {
    let s5 = u32::from(m.r_start).min(read_len);
    let r_end = u32::from(m.r_end_u16()).min(read_len);
    if m.indel_delta != 0
        && r_end > s5 + 2
        && let Some(ops) = encode_indel_cigar_ops(m, read_len, s5, r_end)
    {
        return ops;
    }
    let spans = m.spans_slice();
    let q_sum: u32 = spans.iter().map(|s| s.end.saturating_sub(s.start)).sum();
    if spans.is_empty() || q_sum == 0 || s5 + q_sum > read_len {
        return vec![read_len << 4];
    }
    let mut ops = Vec::with_capacity(spans.len() * 2 + 2);
    if s5 > 0 {
        ops.push((s5 << 4) | 4);
    }
    for (i, sp) in spans.iter().enumerate() {
        push_cigar_gap(&mut ops, spans, i, m.junc_cnt > 0);
        ops.push(sp.end.saturating_sub(sp.start) << 4);
    }
    if read_len > s5 + q_sum {
        ops.push(((read_len - (s5 + q_sum)) << 4) | 4);
    }
    ops
}

fn push_cigar_gap(ops: &mut Vec<u32>, spans: &[AlignedSpan], i: usize, has_junc: bool) {
    if i > 0 {
        let gap = spans[i].start.saturating_sub(spans[i - 1].end);
        if gap > 0 {
            ops.push((gap << 4) | if has_junc || gap > 4 { 3 } else { 2 });
        }
    }
}

pub(crate) fn encode_indel_cigar_ops(
    m: &MateAlignment,
    read_len: u32,
    s5: u32,
    r_end: u32,
) -> Option<Vec<u32>> {
    let spans = m.spans_slice();
    if spans.is_empty() || r_end <= s5 + 2 {
        return None;
    }
    let (indels, n_ind) = m.indels_u16();
    let mut ops = Vec::with_capacity(spans.len() * 2 + n_ind * 2 + 2);
    if s5 > 0 {
        ops.push((s5 << 4) | 4);
    }
    let mut state = (s5, 0usize);
    for (i, sp) in spans.iter().enumerate() {
        push_cigar_gap(&mut ops, spans, i, m.junc_cnt > 0);
        let info = (sp.end.saturating_sub(sp.start), r_end, i + 1 == spans.len());
        crate::ga4gh::push_span_indels(indels, n_ind, info, &mut state, &mut ops)?;
    }
    if state.1 < n_ind || state.0 != r_end {
        return None;
    }
    if read_len > r_end {
        ops.push(((read_len - r_end) << 4) | 4);
    }
    Some(ops)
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
    if raw_qual.len() == len {
        if is_rc {
            buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
        } else {
            buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
        }
    } else {
        for pos in 0..len {
            let hq = ((read.hq_mask[pos >> 6] >> (pos & 63)) & 1) != 0;
            buf.push(if hq { 37 } else { 10 });
        }
    }
}

#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit index < 4")]
const fn bam_nt_code(read: &PackedRead2Bit, pos: usize) -> u8 {
    if pos >= read.len as usize {
        return 0;
    }
    let (w, b) = (pos >> 6, pos & 63);
    if ((read.n_mask[w] >> b) & 1) != 0 {
        return 15;
    }
    let idx = (((read.seq_hi[w] >> b) & 1) << 1) | ((read.seq_lo[w] >> b) & 1);
    [1, 2, 4, 8][idx as usize]
}

fn append_bam_aux_tags(aux: &mut Vec<u8>, m: &MateAlignment, rg_id: Option<&str>) {
    let (nh, nm, [as_lo, as_hi]) = (m.nh.max(1), m.nm(), m.as_score().to_le_bytes());
    aux.extend_from_slice(&[
        b'N', b'H', b'C', nh, b'H', b'I', b'C', 1, b'A', b'S', b'S', as_lo, as_hi, b'N', b'M',
        b'C', nm,
    ]);
    if let Some(jn) = m.junctions_slice().first() {
        match jn.strand {
            SpliceStrand::Forward => aux.extend_from_slice(b"XSA+"),
            SpliceStrand::Reverse => aux.extend_from_slice(b"XSA-"),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
        }
    }
    if m.alt_matches > 0 {
        let hp = if (m.alt_matches & 0x7F) > 0 { 1 } else { 2 };
        aux.extend_from_slice(&[b'H', b'P', b'C', hp]);
    }
    if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
        aux.extend_from_slice(b"RGZ");
        aux.extend_from_slice(id.as_bytes());
        aux.push(0);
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
