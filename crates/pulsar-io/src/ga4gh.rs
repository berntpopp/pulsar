//! `GA4GH` `refget` v2.0 (`sha512t24u`), `SAM` v1.6, and `VRS` v1.3 / `VCF` v4.3 standards module.
// loc-allow: GA4GH refget/SAM/VRS/VCF/FRASER formatters and unit tests

use std::fmt::Write;

use pulsar_core::aligner::{IndexSnp, MateAlignment};
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{AlignedSpan, Fraser2CohortOutlier, SpliceStrand};
use serde::{Deserialize, Serialize};

use crate::fasta::ContigView;
pub use crate::fastq::{FastqPair, read_fastq_pairs};
use crate::pidx_meta::split_section;

/// `SHA-512` round constants from FIPS 180-4.
#[rustfmt::skip]
const K512: [u64; 80] = [
    0x428a_2f98_d728_ae22, 0x7137_4491_23ef_65cd, 0xb5c0_fbcf_ec4d_3b2f, 0xe9b5_dba5_8189_dbbc,
    0x3956_c25b_f348_b538, 0x59f1_11f1_b605_d019, 0x923f_82a4_af19_4f9b, 0xab1c_5ed5_da6d_8118,
    0xd807_aa98_a303_0242, 0x1283_5b01_4570_6fbe, 0x2431_85be_4ee4_b28c, 0x550c_7dc3_d5ff_b4e2,
    0x72be_5d74_f27b_896f, 0x80de_b1fe_3b16_96b1, 0x9bdc_06a7_25c7_1235, 0xc19b_f174_cf69_2694,
    0xe49b_69c1_9ef1_4ad2, 0xefbe_4786_384f_25e3, 0x0fc1_9dc6_8b8c_d5b5, 0x240c_a1cc_77ac_9c65,
    0x2de9_2c6f_592b_0275, 0x4a74_84aa_6ea6_e483, 0x5cb0_a9dc_bd41_fbd4, 0x76f9_88da_8311_53b5,
    0x983e_5152_ee66_dfab, 0xa831_c66d_2db4_3210, 0xb003_27c8_98fb_213f, 0xbf59_7fc7_beef_0ee4,
    0xc6e0_0bf3_3da8_8fc2, 0xd5a7_9147_930a_a725, 0x06ca_6351_e003_826f, 0x1429_2967_0a0e_6e70,
    0x27b7_0a85_46d2_2ffc, 0x2e1b_2138_5c26_c926, 0x4d2c_6dfc_5ac4_2aed, 0x5338_0d13_9d95_b3df,
    0x650a_7354_8baf_63de, 0x766a_0abb_3c77_b2a8, 0x81c2_c92e_47ed_aee6, 0x9272_2c85_1482_353b,
    0xa2bf_e8a1_4cf1_0364, 0xa81a_664b_bc42_3001, 0xc24b_8b70_d0f8_9791, 0xc76c_51a3_0654_be30,
    0xd192_e819_d6ef_5218, 0xd699_0624_5565_a910, 0xf40e_3585_5771_202a, 0x106a_a070_32bb_d1b8,
    0x19a4_c116_b8d2_d0c8, 0x1e37_6c08_5141_ab53, 0x2748_774c_df8e_eb99, 0x34b0_bcb5_e19b_48a8,
    0x391c_0cb3_c5c9_5a63, 0x4ed8_aa4a_e341_8acb, 0x5b9c_ca4f_7763_e373, 0x682e_6ff3_d6b2_b8a3,
    0x748f_82ee_5def_b2fc, 0x78a5_636f_4317_2f60, 0x84c8_7814_a1f0_ab72, 0x8cc7_0208_1a64_39ec,
    0x90be_fffa_2363_1e28, 0xa450_6ceb_de82_bde9, 0xbef9_a3f7_b2c6_7915, 0xc671_78f2_e372_532b,
    0xca27_3ece_ea26_619c, 0xd186_b8c7_21c0_c207, 0xeada_7dd6_cde0_eb1e, 0xf57d_4f7f_ee6e_d178,
    0x06f0_67aa_7217_6fba, 0x0a63_7dc5_a2c8_98a6, 0x113f_9804_bef9_0dae, 0x1b71_0b35_131c_471b,
    0x28db_77f5_2304_7d84, 0x32ca_ab7b_40c7_2493, 0x3c9e_be0a_15c9_bebc, 0x431d_67c4_9c10_0d4c,
    0x4cc5_d4be_cb3e_42b6, 0x597f_299c_fc65_7e2a, 0x5fcb_6fab_3ad6_faec, 0x6c44_198c_4a47_5817,
];

/// Initial `SHA-512` state vector from FIPS 180-4.
#[rustfmt::skip]
const H512_INIT: [u64; 8] = [
    0x6a09_e667_f3bc_c908, 0xbb67_ae85_84ca_a73b, 0x3c6e_f372_fe94_f82b, 0xa54f_f53a_5f1d_36f1,
    0x510e_527f_ade6_82d1, 0x9b05_688c_2b3e_6c1f, 0x1f83_d9ab_fb41_bd6b, 0x5be0_cd19_137e_2179,
];

/// RFC 4648 `Base64url` characters without padding.
const BASE64URL: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";

#[inline]
fn sha512_compress(state: &mut [u64; 8], block: &[u8; 128]) {
    let mut w = [0u64; 80];
    for (slot, chunk) in w.iter_mut().take(16).zip(block.as_chunks::<8>().0) {
        *slot = u64::from_be_bytes(*chunk);
    }
    for t in 16..80 {
        let (w15, w2) = (w[t - 15], w[t - 2]);
        let s0 = w15.rotate_right(1) ^ w15.rotate_right(8) ^ (w15 >> 7);
        let s1 = w2.rotate_right(19) ^ w2.rotate_right(61) ^ (w2 >> 6);
        w[t] = w[t - 16]
            .wrapping_add(s0)
            .wrapping_add(w[t - 7].wrapping_add(s1));
    }
    let mut r = *state;
    for (t, &kt) in K512.iter().enumerate() {
        let s1 = r[4].rotate_right(14) ^ r[4].rotate_right(18) ^ r[4].rotate_right(41);
        let ch = (r[4] & r[5]) ^ ((!r[4]) & r[6]);
        let kw = kt.wrapping_add(w[t]);
        let t1 = r[7].wrapping_add(s1.wrapping_add(ch)).wrapping_add(kw);
        let s0 = r[0].rotate_right(28) ^ r[0].rotate_right(34) ^ r[0].rotate_right(39);
        let maj = (r[0] & r[1]) ^ (r[0] & r[2]) ^ (r[1] & r[2]);
        r.rotate_right(1);
        r[0] = t1.wrapping_add(s0).wrapping_add(maj);
        r[4] = r[4].wrapping_add(t1);
    }
    for (s, rv) in state.iter_mut().zip(r) {
        *s = s.wrapping_add(rv);
    }
}

fn base64url_24(bytes: &[u8; 24]) -> String {
    let mut out = String::with_capacity(32);
    for &[b0, b1, b2] in bytes.as_chunks::<3>().0 {
        out.push(BASE64URL[(b0 >> 2) as usize] as char);
        out.push(BASE64URL[(((b0 & 0x03) << 4) | (b1 >> 4)) as usize] as char);
        out.push(BASE64URL[(((b1 & 0x0f) << 2) | (b2 >> 6)) as usize] as char);
        out.push(BASE64URL[(b2 & 0x3f) as usize] as char);
    }
    out
}

/// Compute `GA4GH` `refget` v2.0 / `VRS` v1.3 `sha512t24u` sequence identifier.
#[must_use]
pub fn ga4gh_sha512t24u(seq: &[u8]) -> String {
    let (mut state, mut buf, mut len, mut total) = (H512_INIT, [0u8; 128], 0usize, 0u128);
    for &b in seq.iter().filter(|b| !b.is_ascii_whitespace()) {
        buf[len] = b.to_ascii_uppercase();
        len += 1;
        total += 1;
        if len == 128 {
            sha512_compress(&mut state, &buf);
            len = 0;
        }
    }
    buf[len] = 0x80;
    len += 1;
    if len > 112 {
        buf[len..128].fill(0);
        sha512_compress(&mut state, &buf);
        len = 0;
    }
    buf[len..112].fill(0);
    buf[112..128].copy_from_slice(&(total << 3).to_be_bytes());
    sha512_compress(&mut state, &buf);
    let mut out = [0u8; 24];
    for (i, w) in state.iter().take(3).enumerate() {
        out[i * 8..(i + 1) * 8].copy_from_slice(&w.to_be_bytes());
    }
    base64url_24(&out)
}

/// Compute `GA4GH` sequence identifier CURIE (`ga4gh:SQ.<sha512t24u>`).
#[must_use]
pub fn ga4gh_sq_curie(seq: &[u8]) -> String {
    format!("ga4gh:SQ.{}", ga4gh_sha512t24u(seq))
}

/// The contig's stored `@SQ` curie, else [`ga4gh_sq_curie`] of its sequence.
fn contig_curie<C: ContigView>(c: &C) -> String {
    c.contig_sq_curie()
        .map_or_else(|| ga4gh_sq_curie(c.contig_seq()), str::to_owned)
}

const PIDX_SQ_MAGIC: &[u8; 8] = b"PSQC0001";

/// Per-contig `(LN, @SQ curie)` records stored in a `.pidx` metadata trailer.
pub type SqCurieRecords = Vec<(u64, String)>;

/// Append a `.pidx` metadata trailer of per-contig `(LN, @SQ curie)` records, then the section
/// byte length (`u64` LE) and the `PSQC0001` magic; earlier metadata stays an untouched prefix.
#[expect(clippy::cast_possible_truncation, reason = "curies are 41 bytes")]
pub fn append_sq_curies_meta<C: ContigView>(meta: &mut Vec<u8>, contigs: &[C]) {
    let curies: Vec<String> = contigs
        .par_iter()
        .with_max_len(1)
        .map(contig_curie)
        .collect();
    let start = meta.len();
    for (c, curie) in contigs.iter().zip(&curies) {
        meta.extend_from_slice(&(c.contig_seq().len() as u64).to_le_bytes());
        meta.push(curie.len() as u8);
        meta.extend_from_slice(curie.as_bytes());
    }
    meta.extend_from_slice(&((meta.len() - start) as u64).to_le_bytes());
    meta.extend_from_slice(PIDX_SQ_MAGIC);
}

/// Split `.pidx` metadata into the leading bytes and the stored `(LN, curie)` records
/// (`None` when there is no valid trailer, e.g. a `.pidx` from before `#371`).
#[must_use]
pub fn split_sq_curies_meta(meta: &[u8]) -> (&[u8], Option<SqCurieRecords>) {
    parse_sq_trailer(meta).map_or((meta, None), |(head, v)| (head, Some(v)))
}

fn parse_sq_trailer(meta: &[u8]) -> Option<(&[u8], SqCurieRecords)> {
    let (head, mut sec) = split_section(meta, *PIDX_SQ_MAGIC)?;
    let mut out = Vec::new();
    while let Some((ln, tail)) = sec.split_first_chunk::<8>() {
        let (&n, tail) = tail.split_first()?;
        let (s, tail) = tail.split_at_checked(usize::from(n))?;
        out.push((
            u64::from_le_bytes(*ln),
            core::str::from_utf8(s).ok()?.to_owned(),
        ));
        sec = tail;
    }
    sec.is_empty().then_some((head, out))
}

/// `GA4GH` `VRS` v1.3 0-based interbase `SequenceLocation`.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct VrsSequenceLocation {
    pub sequence_id: String,
    pub start: u32,
    pub end: u32,
}

/// Normalize `VCF` v4.3 allele by parsimonious left-alignment (Tan et al., 2015).
#[must_use]
pub fn normalize_vcf_allele(
    ref_seq: &[u8],
    mut pos_0b: u32,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> (u32, Vec<u8>, Vec<u8>) {
    if ref_allele == alt_allele {
        return (pos_0b, ref_allele.to_vec(), alt_allele.to_vec());
    }
    let (mut r, mut a) = (ref_allele.to_vec(), alt_allele.to_vec());
    loop {
        if r.last() == a.last()
            && !r.is_empty()
            && !a.is_empty()
            && (pos_0b > 0 || (r.len() > 1 && a.len() > 1))
        {
            r.pop();
            a.pop();
        } else if !((r.is_empty() || a.is_empty()) && pos_0b > 0) {
            break;
        }
        if (r.is_empty() || a.is_empty()) && pos_0b > 0 {
            pos_0b -= 1;
            let base = ref_seq.get(pos_0b as usize).copied().unwrap_or(b'N');
            r.insert(0, base);
            a.insert(0, base);
        }
    }
    while r.len() > 1 && a.len() > 1 && r.first() == a.first() {
        r.remove(0);
        a.remove(0);
        pos_0b += 1;
    }
    (pos_0b, r, a)
}

/// `--rg` as a header line: `@RG` and tab-separated tags. Accepts tabs, literal `\\t` or, when there
/// are neither, spaces before each `XX:` tag (`ID:a SM:b DS:two words`), with or without `@RG`.
#[must_use]
pub fn normalize_rg_line(read_group: &str) -> String {
    let mut line = read_group.trim().replace("\\t", "\t");
    if !line.contains('\t') {
        let is_tag = |w: &str| {
            let b = w.as_bytes();
            b.len() > 2
                && b[0].is_ascii_alphabetic()
                && b[1].is_ascii_alphanumeric()
                && b[2] == b':'
        };
        let words = line.split(' ').filter(|w| !w.is_empty());
        line = words.fold(String::new(), |mut out, w| {
            if !out.is_empty() {
                out.push(if is_tag(w) { '\t' } else { ' ' });
            }
            out + w
        });
    }
    if !line.starts_with("@RG\t") {
        line.insert_str(0, "@RG\t");
    }
    line
}

fn rg_tag(read_group: &str, tag: &str) -> Option<String> {
    normalize_rg_line(read_group)
        .split('\t')
        .find_map(|tok| tok.strip_prefix(tag).map(str::trim))
        .filter(|v| !v.is_empty())
        .map(str::to_owned)
}

/// The read-group identifier (`ID:<id>`) of an `@RG` line in any form of [`normalize_rg_line`].
#[must_use]
pub fn extract_rg_id(read_group: &str) -> Option<String> {
    rg_tag(read_group, "ID:")
}

/// The sample name (`SM:<sample>`) of an `@RG` line in any form of [`normalize_rg_line`].
#[must_use]
pub fn extract_rg_sample(read_group: &str) -> Option<String> {
    rg_tag(read_group, "SM:")
}

/// Format `GA4GH` `SAM` v1.6 header with optional `@RG` and single merged `@PG` line.
#[must_use]
pub fn format_sam_header_with_rg_and_cl<C: ContigView>(
    contigs: &[C],
    program_version: &str,
    read_group: Option<&str>,
    command_line: Option<&str>,
) -> String {
    let mut out = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    // One task per contig: default splitting hashes chr1..chr12 (1.6 Gbp) on one thread for ~7 s.
    let curies: Vec<String> = contigs
        .par_iter()
        .with_max_len(1)
        .map(contig_curie)
        .collect();
    for (c, curie) in contigs.iter().zip(&curies) {
        let _ = writeln!(
            out,
            "@SQ\tSN:{}\tLN:{}\tDS:{curie}",
            c.contig_name(),
            c.contig_seq().len()
        );
    }
    if let Some(rg) = read_group.filter(|s| !s.trim().is_empty()) {
        let _ = writeln!(out, "{}", normalize_rg_line(rg));
    }
    match command_line.map(str::trim).filter(|s| !s.is_empty()) {
        Some(cl) if cl.starts_with("@PG\t") => _ = writeln!(out, "{cl}"),
        Some(cl) => {
            let _ = writeln!(
                out,
                "@PG\tID:PULSAR\tPN:pulsar\tVN:{program_version}\tCL:{cl}"
            );
        }
        None => _ = writeln!(out, "@PG\tID:PULSAR\tPN:pulsar\tVN:{program_version}"),
    }
    out
}

/// Format `GA4GH` `SAM` v1.6 header with `AN` tags carrying `ga4gh:SQ.<digest>`.
#[must_use]
pub fn format_sam_header<C: ContigView>(contigs: &[C], program_version: &str) -> String {
    format_sam_header_with_rg_and_cl(contigs, program_version, None, None)
        .replace("\tDS:ga4gh:", "\tAN:ga4gh:")
}

/// Append both `R1` and `R2` `GA4GH` `SAM` v1.6 lines for a paired-end [`FastqPair`] to `out`.
pub fn append_paired_sam_records(
    out: &mut String,
    pair: &FastqPair,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    append_paired_sam_records_with_rg(out, pair, mates, chrom_names, None);
}

/// Append `GA4GH` `SAM` v1.6 lines (`R1`+`R2` for paired-end, single record for single-end) with optional `RG:Z:<id>`.
pub fn append_paired_sam_records_with_rg(
    out: &mut String,
    p: &FastqPair,
    (m1, m2): (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
    rg_id: Option<&str>,
) {
    let (s1, s2) = long_mate_seqs(p);
    if p.r2.is_unpaired() && m2.is_none() {
        append_one_mate_sam(
            out,
            (&p.id, None, rg_id),
            (&p.r1, s1, &p.q1),
            (m1, None),
            chrom_names,
        );
        return;
    }
    append_one_mate_sam(
        out,
        (&p.id, Some(true), rg_id),
        (&p.r1, s1, &p.q1),
        (m1, m2),
        chrom_names,
    );
    append_one_mate_sam(
        out,
        (&p.id, Some(false), rg_id),
        (&p.r2, s2, &p.q2),
        (m2, m1),
        chrom_names,
    );
}

/// Over-length ASCII `(R1, R2)` sequences of `p` (`None` when both mates are packed).
pub(crate) fn long_mate_seqs(p: &FastqPair) -> (Option<&[u8]>, Option<&[u8]>) {
    p.long_seqs.as_deref().map_or((None, None), |(a, b)| {
        (Some(a.as_slice()), Some(b.as_slice()))
    })
}

/// Uppercase `ACGTN` bases of `seq`, reverse-complemented when `is_rc`.
pub(crate) fn oriented_ascii(seq: &[u8], is_rc: bool) -> Vec<u8> {
    if !is_rc {
        return seq.to_vec();
    }
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn push_sam_seq_and_qual(
    out: &mut String,
    (read, raw): (&PackedRead2Bit, Option<&[u8]>),
    qual: &[u8],
    is_rc: bool,
) {
    let r_len = raw.map_or(usize::from(read.len), <[u8]>::len);
    if r_len == 0 {
        out.push('*');
    } else if let Some(seq) = raw {
        out.extend(oriented_ascii(seq, is_rc).into_iter().map(char::from));
    } else {
        let oriented = if is_rc { read.revcomp() } else { *read };
        for i in 0..r_len {
            let (w, b) = (i >> 6, i & 63);
            let ch = if ((oriented.n_mask[w] >> b) & 1) != 0 {
                'N'
            } else {
                let idx = (((oriented.seq_hi[w] >> b) & 1) << 1) | ((oriented.seq_lo[w] >> b) & 1);
                #[expect(clippy::cast_possible_truncation, reason = "idx in 0..4")]
                char::from(b"ACGT"[idx as usize])
            };
            out.push(ch);
        }
    }
    out.push('\t');
    if qual.len() != r_len || qual.is_empty() {
        out.push('*');
    } else if is_rc {
        for &q in qual.iter().rev() {
            out.push(char::from(q));
        }
    } else if let Ok(s) = std::str::from_utf8(qual) {
        out.push_str(s);
    } else {
        for &q in qual {
            out.push(char::from(q));
        }
    }
}

fn append_one_mate_sam(
    out: &mut String,
    (qname, mate_role, rg_id): (&str, Option<bool>, Option<&str>),
    (read, raw, qual): (&PackedRead2Bit, Option<&[u8]>, &[u8]),
    (this_mate, other_mate): (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    let read_len = raw.map_or(usize::from(read.len), <[u8]>::len);
    let mut flag: u16 = mate_role.map_or(0x0000, |f| if f { 0x0041 } else { 0x0081 });
    let Some(m) = this_mate else {
        let (rname, pos, rnext, pnext) = if let Some(o) = other_mate {
            flag |= if o.is_rc { 0x0024 } else { 0x0004 };
            let rn = chrom_names.get(usize::from(o.chrom_id)).map_or("*", |&s| s);
            let p = o.start_pos() + 1;
            (rn, p, "=", p)
        } else {
            flag |= if mate_role.is_some() { 0x000C } else { 0x0004 };
            ("*", 0, "*", 0)
        };
        let _ = write!(
            out,
            "{qname}\t{flag}\t{rname}\t{pos}\t0\t*\t{rnext}\t{pnext}\t0\t"
        );
        push_sam_seq_and_qual(out, (read, raw), qual, false);
        if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
            let _ = write!(out, "\tRG:Z:{id}");
        }
        out.push('\n');
        return;
    };
    if m.is_rc {
        flag |= 0x0010;
    }
    let (rnext, pnext, tlen) =
        resolve_mate_sam_fields(m, other_mate, mate_role, &mut flag, chrom_names);
    let rname = chrom_names.get(usize::from(m.chrom_id)).map_or("*", |&s| s);
    let pos = m.start_pos() + 1;
    let (mapq, nh) = (m.mapq(), m.nh.max(1));
    let _ = write!(out, "{qname}\t{flag}\t{rname}\t{pos}\t{mapq}\t");
    push_mate_cigar(out, m, read_len);
    let _ = write!(out, "\t{rnext}\t{pnext}\t{tlen}\t");
    push_sam_seq_and_qual(out, (read, raw), qual, m.is_rc);
    let _ = write!(out, "\tNH:i:{nh}\tNM:i:{}", m.nm());
    append_mate_sam_tags(out, m, rg_id);
    out.push('\n');
}

fn resolve_mate_sam_fields<'a>(
    m: &MateAlignment,
    other: Option<&MateAlignment>,
    mate_role: Option<bool>,
    flag: &mut u16,
    chrom_names: &[&'a str],
) -> (&'a str, u32, i64) {
    let Some(is_first) = mate_role else {
        return ("*", 0, 0);
    };
    let Some(o) = other else {
        *flag |= 0x0008;
        return ("=", m.start_pos() + 1, 0);
    };
    if o.is_rc {
        *flag |= 0x0020;
    }
    if m.chrom_id == o.chrom_id {
        let tlen = i64::from(compute_pair_tlen(m, Some(o), is_first, flag));
        ("=", o.start_pos() + 1, tlen)
    } else {
        let rnext = chrom_names.get(usize::from(o.chrom_id)).map_or("*", |&s| s);
        (rnext, o.start_pos() + 1, 0)
    }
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
    let span = i32::try_from(
        m.end_pos()
            .max(o.end_pos())
            .saturating_sub(m.start_pos().min(o.start_pos())),
    )
    .unwrap_or(0);
    if (m.start_pos(), !is_first) >= (o.start_pos(), is_first) {
        -span
    } else {
        span
    }
}

pub(crate) fn encode_mate_cigar_ops(m: &MateAlignment, read_len: u32) -> Vec<u32> {
    let (s5, r_end) = (
        u32::from(m.r_start).min(read_len),
        u32::from(m.r_end_u16()).min(read_len),
    );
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
    let gap = i
        .checked_sub(1)
        .map_or(0, |p| spans[i].start.saturating_sub(spans[p].end));
    if gap > 0 {
        ops.push((gap << 4) | if has_junc || gap > 4 { 3 } else { 2 });
    }
}

fn encode_indel_cigar_ops(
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
        push_span_indels(indels, n_ind, info, &mut state, &mut ops)?;
    }
    if state.1 < n_ind || state.0 != r_end {
        return None;
    }
    if read_len > r_end {
        ops.push(((read_len - r_end) << 4) | 4);
    }
    Some(ops)
}

fn push_mate_cigar(out: &mut String, m: &MateAlignment, read_len: usize) {
    let rl_u32 = u32::try_from(read_len).unwrap_or(0);
    let ops = encode_mate_cigar_ops(m, rl_u32);
    if ops.is_empty() {
        out.push('*');
        return;
    }
    for op in ops {
        let ch = char::from(b"MIDNSHP=X"[(op & 0xF).min(8) as usize]);
        let _ = write!(out, "{}{ch}", op >> 4);
    }
}

/// Format the CIGAR string for a short-read [`MateAlignment`] of length `read_len`.
#[must_use]
pub fn build_mate_cigar(m: &MateAlignment, read_len: usize) -> String {
    let mut s = String::with_capacity(16);
    push_mate_cigar(&mut s, m, read_len);
    s
}

pub(crate) fn push_span_indels(
    indels: [(u16, i8); 2],
    n_ind: usize,
    span_info: (u32, u32, bool),
    state: &mut (u32, usize),
    ops: &mut Vec<u32>,
) -> Option<()> {
    let (mut ref_rem, r_end, is_last) = span_info;
    while state.1 < n_ind {
        let (r_pos, delta) = (u32::from(indels[state.1].0), indels[state.1].1);
        let len = u32::from(delta.unsigned_abs());
        let (ins, del) = if delta < 0 { (len, 0) } else { (0, len) };
        let raw_m = r_pos.saturating_sub(state.0).max(1);
        if !is_last && raw_m + del >= ref_rem {
            break;
        }
        let max_m = r_end.saturating_sub(state.0 + ins + 1);
        if max_m == 0 {
            return None;
        }
        let m_len = raw_m.min(max_m);
        ops.push(m_len << 4);
        ops.push((len << 4) | if delta < 0 { 1 } else { 2 });
        state.0 += m_len + ins;
        ref_rem = ref_rem.saturating_sub(m_len + del);
        state.1 += 1;
    }
    let tail_m = if is_last {
        r_end.checked_sub(state.0)?
    } else {
        ref_rem
    };
    (tail_m > 0).then(|| {
        ops.push(tail_m << 4);
        state.0 += tail_m;
    })
}

fn append_mate_sam_tags(out: &mut String, m: &MateAlignment, rg_id: Option<&str>) {
    let _ = write!(out, "\tHI:i:1\tAS:i:{}", m.as_score());
    if let Some(jn) = m.junctions_slice().first() {
        match jn.strand {
            SpliceStrand::Forward => out.push_str("\tXS:A:+"),
            SpliceStrand::Reverse => out.push_str("\tXS:A:-"),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
        }
    }
    if m.hp != 0 {
        let _ = write!(out, "\tHP:i:{}\tPS:i:{}", m.hp, m.ps);
    }
    if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
        let _ = write!(out, "\tRG:Z:{id}");
    }
}

/// Nearest phased `VCF` v4.3 / `GA4GH VRS` v1.3 variant paired with a splice junction.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhasedVrsVariant {
    pub vcf_id_chr: String,
    pub vcf_id_bare: String,
    pub distance_bp: i32,
    pub vrs_location: VrsSequenceLocation,
    pub ref_allele: String,
    pub alt_allele: String,
}

/// Aberrant splice junction outlier record with `GA4GH VRS` v1.3 variant coordinates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2SpliceRecord {
    pub sample_id: String,
    pub chrom: String,
    pub donor_0b: u32,
    pub acceptor_0b: u32,
    pub strand: char,
    pub n_split: u32,
    pub u_nonsplit: u32,
    #[serde(default)]
    pub u_donor: u32,
    #[serde(default)]
    pub u_acceptor: u32,
    pub total_denom: u32,
    pub jaccard: f64,
    pub cohort_mean_jaccard: f64,
    pub delta_jaccard: f64,
    pub z_score: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    pub nearest_variant: Option<PhasedVrsVariant>,
}

fn find_nearest_vrs_variant<C: ContigView>(
    contig: &C,
    sq_curie: &str,
    out: &Fraser2CohortOutlier,
    snps: &[IndexSnp],
) -> Option<PhasedVrsVariant> {
    let key = out.row.key;
    let chr_start = snps.partition_point(|s| s.chrom_id < key.chrom_id());
    let chr_end = snps.partition_point(|s| s.chrom_id <= key.chrom_id());
    let chr_snps = &snps[chr_start..chr_end];
    if chr_snps.is_empty() {
        return None;
    }
    let di = chr_snps.partition_point(|s| s.pos_0b < key.donor_pos());
    let ai = chr_snps.partition_point(|s| s.pos_0b < key.acceptor_pos());
    let d_cand = &chr_snps[di.saturating_sub(1)..(di + 2).min(chr_snps.len())];
    let a_cand = &chr_snps[ai.saturating_sub(1)..(ai + 2).min(chr_snps.len())];
    let best = d_cand.iter().chain(a_cand.iter()).min_by_key(|s| {
        s.pos_0b
            .abs_diff(key.donor_pos())
            .min(s.pos_0b.abs_diff(key.acceptor_pos()))
    })?;
    let d_don = i64::from(best.pos_0b) - i64::from(key.donor_pos());
    let d_acc = i64::from(best.pos_0b) - i64::from(key.acceptor_pos());
    let use_don = d_don.abs() <= d_acc.abs();
    let dist_i64 = if use_don { d_don } else { d_acc };
    let distance_bp = i32::try_from(dist_i64).unwrap_or(i32::MAX);
    let seq = contig.contig_seq();
    let name = contig.contig_name();
    let ref_b = *seq.get(best.pos_0b as usize).unwrap_or(&b'N');
    let alt_up = [best.alt_base.to_ascii_uppercase()];
    let (norm_pos, r_vec, a_vec) = normalize_vcf_allele(seq, best.pos_0b, &[ref_b], &alt_up);
    let ref_allele = String::from_utf8_lossy(&r_vec).into_owned();
    let alt_allele = String::from_utf8_lossy(&a_vec).into_owned();
    let bare_chr = name.strip_prefix("chr").unwrap_or(name);
    let pos_1b = norm_pos + 1;
    #[expect(clippy::cast_possible_truncation, reason = "normalized allele < 4Gbp")]
    let end_0b = norm_pos + (r_vec.len() as u32);
    Some(PhasedVrsVariant {
        vcf_id_chr: format!("chr{bare_chr}-{pos_1b}-{ref_allele}-{alt_allele}"),
        vcf_id_bare: format!("{bare_chr}-{pos_1b}-{ref_allele}-{alt_allele}"),
        distance_bp,
        vrs_location: VrsSequenceLocation {
            sequence_id: sq_curie.to_owned(),
            start: norm_pos,
            end: end_0b,
        },
        ref_allele,
        alt_allele,
    })
}

/// Pair `FRASER 2.0` cohort splice outliers with `GA4GH VRS` v1.3 variants.
#[must_use]
pub fn build_fraser2_records<C: ContigView>(
    sample_id: &str,
    contigs: &[C],
    outliers: &[Fraser2CohortOutlier],
    snps: &[IndexSnp],
) -> Vec<Fraser2SpliceRecord> {
    if outliers.is_empty() {
        return Vec::new();
    }
    let mut sorted_snps = snps.to_vec();
    sorted_snps.sort_unstable_by_key(|s| (s.chrom_id, s.pos_0b));
    let curies: Vec<String> = if sorted_snps.is_empty() {
        Vec::new()
    } else {
        contigs
            .par_iter()
            .with_max_len(1)
            .map(contig_curie)
            .collect()
    };
    outliers
        .iter()
        .map(|o| {
            let key = o.row.key;
            let cid = usize::from(key.chrom_id());
            let chrom = contigs
                .get(cid)
                .map_or_else(|| format!("chr{cid}"), |c| c.contig_name().to_owned());
            let nearest_variant = contigs
                .get(cid)
                .zip(curies.get(cid))
                .and_then(|(c, sq)| find_nearest_vrs_variant(c, sq, o, &sorted_snps));
            let strand = match key.strand() {
                SpliceStrand::Forward => '+',
                SpliceStrand::Reverse => '-',
                SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
            };
            Fraser2SpliceRecord {
                sample_id: sample_id.to_owned(),
                chrom,
                donor_0b: key.donor_pos(),
                acceptor_0b: key.acceptor_pos(),
                strand,
                n_split: o.row.split_count,
                u_nonsplit: o.row.unsplit_donor.saturating_add(o.row.unsplit_acceptor),
                u_donor: o.row.unsplit_donor,
                u_acceptor: o.row.unsplit_acceptor,
                total_denom: o.total_denom,
                jaccard: o.row.jaccard,
                cohort_mean_jaccard: o.cohort_mean_jaccard,
                delta_jaccard: o.delta_jaccard,
                z_score: o.z_score,
                p_value: o.p_value,
                padj_fdr: o.padj_fdr,
                nearest_variant,
            }
        })
        .collect()
}

/// Format `FRASER 2.0` / `DROP` aberrant splicing outlier table as deterministic TSV.
#[must_use]
pub fn format_fraser2_tsv(records: &[Fraser2SpliceRecord]) -> String {
    let mut out = String::from(
        "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\tcohort_mean_jaccard\tdelta_jaccard\tz_score\tp_value\tpadj_fdr\tvcf_variant\tvrs_sequence_id\tu_donor\tu_acceptor\n",
    );
    for r in records {
        let (vcf_id, vrs_sq) = r.nearest_variant.as_ref().map_or((".", "."), |v| {
            (v.vcf_id_chr.as_str(), v.vrs_location.sequence_id.as_str())
        });
        let (sid, chr, don, acc, st) =
            (&r.sample_id, &r.chrom, r.donor_0b, r.acceptor_0b, r.strand);
        let (ns, un, td) = (r.n_split, r.u_nonsplit, r.total_denom);
        let (jac, cm, dj) = (r.jaccard, r.cohort_mean_jaccard, r.delta_jaccard);
        let (zs, pv, fdr) = (r.z_score, r.p_value, r.padj_fdr);
        let (ud, ua) = (r.u_donor, r.u_acceptor);
        let _ = writeln!(
            out,
            "{sid}\t{chr}\t{don}\t{acc}\t{st}\t{ns}\t{un}\t{td}\t{jac:.6}\t{cm:.6}\t{dj:.6}\t{zs:.4}\t{pv:.6e}\t{fdr:.6e}\t{vcf_id}\t{vrs_sq}\t{ud}\t{ua}"
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use pulsar_core::splicing::{Fraser2JaccardRow, PackedJunctionKey};

    #[test]
    fn extract_rg_sample_parses_tab_escaped_and_space_forms() {
        assert_eq!(
            extract_rg_sample("@RG\tID:S1\tSM:PROBAND_1\tPL:ILLUMINA").as_deref(),
            Some("PROBAND_1")
        );
        assert_eq!(
            extract_rg_sample("ID:S1\\tSM:PROBAND_1").as_deref(),
            Some("PROBAND_1")
        );
        assert_eq!(
            extract_rg_sample("ID:S1 SM:PROBAND_1").as_deref(),
            Some("PROBAND_1")
        );
        assert_eq!(extract_rg_sample("ID:S1\tPL:ILLUMINA"), None);
        // IO-14: the header, the `RG:Z` tags and the sample name read the space form alike.
        let line = "@RG\tID:a\tSM:b\tDS:two words";
        for form in [
            line,
            "ID:a SM:b DS:two words",
            "@RG ID:a  SM:b DS:two words",
        ] {
            assert_eq!(normalize_rg_line(form), line, "{form}");
            assert_eq!(extract_rg_id(form).as_deref(), Some("a"), "{form}");
        }
        assert_eq!(extract_rg_id("ID:a b\tSM:s").as_deref(), Some("a b"));
        assert_eq!(extract_rg_sample("ID:S1\tSM:   "), None);
    }

    #[test]
    fn format_fraser2_tsv_emits_u_donor_and_u_acceptor_alongside_u_nonsplit() {
        let key = PackedJunctionKey::new(0, 100, 200, SpliceStrand::Forward).expect("key");
        let out = Fraser2CohortOutlier {
            sample_idx: 0,
            row: Fraser2JaccardRow {
                key,
                split_count: 10,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: 10,
                acceptor_split_sum: 10,
                unsplit_donor: 4,
                unsplit_acceptor: 7,
                jaccard: 10.0 / 21.0,
            },
            total_denom: 21,
            cohort_mean_jaccard: 0.5,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        };
        let contig = crate::fasta::FastaContig {
            name: "chr1".into(),
            seq: b"ACGT".to_vec(),
        };
        let recs = build_fraser2_records("PROBAND_1", &[contig], &[out], &[]);
        assert_eq!(
            (recs[0].u_nonsplit, recs[0].u_donor, recs[0].u_acceptor),
            (11, 4, 7)
        );
        let tsv = format_fraser2_tsv(&recs);
        let mut lines = tsv.lines();
        let hdr = lines.next().unwrap_or_default();
        assert!(hdr.ends_with("\tvcf_variant\tvrs_sequence_id\tu_donor\tu_acceptor"));
        let row = lines.next().unwrap_or_default();
        assert!(row.starts_with("PROBAND_1\tchr1\t100\t200\t+\t10\t11\t21\t"));
        assert!(row.ends_with("\t.\t.\t4\t7"));
    }
}
