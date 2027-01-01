//! Minimal pure-Rust binary BAM v1 reader for `STAR` and `FRASER 2.0` validation (writer: `bam_write.rs`).
//! Decompresses BGZF streams and groups primary mates by `(qname, chrom_id)`.

use std::fs::File;
use std::io::{self, BufReader, ErrorKind, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

pub use crate::bam_write::{
    BGZF_EOF, MatePair, StreamingBamWriter, compress_bgzf_block, write_bam_eof_block,
    write_bam_header_to_writer, write_bam_records_chunk, write_paired_bam_file,
    write_paired_bam_file_with_rg_and_cl,
};
use crate::error::IoError;
#[cfg(test)]
use crate::ga4gh::RecordStyle;
use crate::retry_io::RetryIo;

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

pub(crate) fn bad_bam(msg: &str) -> io::Error {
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
    let file = RetryIo::new(File::open(path)?);
    let mut rdr = BufReader::with_capacity(128 * 1024, MultiGzDecoder::new(file));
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
            bad_bam("BAM uses >255 contigs with reads (pulsar supports 255); filter to primary contigs first")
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

#[cfg(test)]
mod tests {
    use pulsar_core::seq::PackedRead2Bit;

    use super::*;
    use crate::bam_write::{encode_bam_header_bytes, flush_bgzf_blocks};
    use crate::fastq::FastqPair;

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
        write_bam_records_chunk(&mut bam, &[pair], &[(None, None)], &RecordStyle::default())?;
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
}
