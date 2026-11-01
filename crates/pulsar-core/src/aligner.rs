//! End-to-end Variant-Aware Spliced Aligner (`VariantSplicedIndex` + RY-binned execution).

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

pub use crate::aligner_exec::{AlignBatchSummary, AlignConfig, FragmentLocus, align_paired_batch};
use crate::index::{PulsarHashIndex, RefAltCacheBlock, build_hash_index_from_seeds};
use crate::realign::{MAX_TEMPLATE_LEN, SplicedLocusTemplate};
use crate::seq::{PackedRead2Bit, SYNCMER_K, extract_2bit_syncmers};
use crate::splicing::SpliceStrand;

/// Flat coordinates in `[0, VIRTUAL_COORD_BASE)` map to concatenated contigs (`<= 3.75 Gbp`);
/// `[VIRTUAL_COORD_BASE, 0xF000_0000)` encodes `(win_id << 9) | tpl_pos` (`< SENTINEL_NIBBLE_MASK`).
pub(crate) const VIRTUAL_COORD_BASE: u32 = 0xE000_0000;
const CHUNK_LEN: usize = 192;
const EXACT_CHUNK_STRIDE: usize = CHUNK_LEN - SYNCMER_K; // 171 bp: covers every 21-mer once

/// Input reference chromosome for [`VariantSplicedIndex::build`].
#[derive(Debug, Clone)]
pub struct IndexContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Input biallelic VCF SNP (`0`-based coordinate) for [`VariantSplicedIndex::build`].
#[derive(Debug, Copy, Clone)]
pub struct IndexSnp {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub alt_base: u8,
}

/// Input GTF spliced transcript model (`0`-based half-open sorted exons) for [`VariantSplicedIndex::build`].
#[derive(Debug, Clone)]
pub struct IndexTranscript {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub exons: Vec<(u32, u32)>,
}

/// Contiguous exonic segment inside a 384-bp [`VirtualTranscriptWindow`].
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TemplateExonSeg {
    pub tpl_offset: u16,
    pub genomic_start: u32,
    pub len: u16,
}

/// Pre-synthesized `<= 384`-bp mature-mRNA [`SplicedLocusTemplate`] spanning `>= 1` GTF intron.
#[derive(Debug, Clone)]
pub struct VirtualTranscriptWindow {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub template: SplicedLocusTemplate,
    pub segments: Vec<TemplateExonSeg>,
}

/// Per-chromosome dual-allele sequence and 64-byte `RefAltCacheBlock` array.
#[derive(Debug, Clone)]
pub struct IndexedChrom {
    pub name: String,
    pub flat_offset: u32,
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub blocks: Vec<RefAltCacheBlock>,
}

/// Complete in-memory Variant-Aware Spliced Index.
#[derive(Debug)]
pub struct VariantSplicedIndex {
    pub chroms: Vec<IndexedChrom>,
    pub virtual_windows: Vec<VirtualTranscriptWindow>,
    pub hash_index: PulsarHashIndex,
    pub total_seeds: usize,
}

impl VariantSplicedIndex {
    /// Build a [`VariantSplicedIndex`] from reference contigs, VCF SNPs, and GTF transcripts.
    #[must_use]
    pub fn build(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
    ) -> Self {
        let chroms = build_indexed_chroms(contigs, snps);
        let virtual_windows = build_virtual_transcript_windows(&chroms, transcripts);

        let mut seeds = collect_genomic_syncmer_seeds(&chroms);
        seeds.extend(collect_virtual_window_seeds(&virtual_windows));

        let total_seeds = seeds.len();
        let target_buckets = (total_seeds.div_ceil(4)).next_power_of_two().max(64);
        let bucket_bits = target_buckets.trailing_zeros().clamp(6, 24);
        let hash_index = build_hash_index_from_seeds(&seeds, bucket_bits);

        Self {
            chroms,
            virtual_windows,
            hash_index,
            total_seeds,
        }
    }

    /// Resolve a genomic `flat_coord` (`< VIRTUAL_COORD_BASE`) into `(chrom_id, pos_0b)`.
    #[inline]
    #[must_use]
    pub fn resolve_genomic_coord(&self, flat_coord: u32) -> Option<(u8, u32)> {
        if flat_coord >= VIRTUAL_COORD_BASE || self.chroms.is_empty() {
            return None;
        }
        let idx = self
            .chroms
            .partition_point(|c| c.flat_offset <= flat_coord)
            .saturating_sub(1);
        let chr = &self.chroms[idx];
        let rel = flat_coord - chr.flat_offset;
        if (rel as usize) < chr.ref_seq.len() {
            u8::try_from(idx).ok().map(|cid| (cid, rel))
        } else {
            None
        }
    }

    /// Synthesize a genomic `<= 384`-bp [`SplicedLocusTemplate`] starting at `genomic_start`.
    #[must_use]
    pub fn make_genomic_template(
        &self,
        chrom_id: u8,
        genomic_start: u32,
        window_len: usize,
    ) -> Option<(SplicedLocusTemplate, u32)> {
        let chr = self.chroms.get(usize::from(chrom_id))?;
        let start = (genomic_start as usize).min(chr.ref_seq.len());
        let end = (start + window_len.min(MAX_TEMPLATE_LEN)).min(chr.ref_seq.len());
        if end <= start {
            return None;
        }
        let start_u32 = u32::try_from(start).ok()?;
        Some((
            SplicedLocusTemplate::from_ref_alt_ascii(
                &chr.ref_seq[start..end],
                &chr.alt_seq[start..end],
            ),
            start_u32,
        ))
    }
}

#[inline]
pub(crate) const fn pack_virtual_coord(win_id: u32, tpl_pos: u16) -> Option<u32> {
    if win_id >= (1 << 19) || tpl_pos >= 512 {
        return None;
    }
    Some(VIRTUAL_COORD_BASE | (win_id << 9) | (tpl_pos as u32))
}

#[inline]
pub(crate) const fn unpack_virtual_coord(coord: u32) -> (u32, u16) {
    let raw = coord - VIRTUAL_COORD_BASE;
    (raw >> 9, (raw & 0x1FF) as u16)
}

fn build_indexed_chroms(contigs: &[IndexContig], snps: &[IndexSnp]) -> Vec<IndexedChrom> {
    let mut snp_map: FxHashMap<u8, Vec<(u32, u8)>> = FxHashMap::default();
    for s in snps {
        snp_map
            .entry(s.chrom_id)
            .or_default()
            .push((s.pos_0b, s.alt_base));
    }

    let mut out = Vec::with_capacity(contigs.len());
    let mut flat_offset = 0u32;
    for (idx, c) in contigs.iter().enumerate() {
        let chrom_id = u8::try_from(idx).unwrap_or(u8::MAX);
        let mut alt_seq = c.seq.clone();
        let mut snp_opt = vec![None; c.seq.len()];
        if let Some(list) = snp_map.get(&chrom_id) {
            for &(pos, alt) in list {
                let p = pos as usize;
                if p < c.seq.len() && is_acgt(c.seq[p]) && is_acgt(alt) {
                    alt_seq[p] = alt;
                    snp_opt[p] = Some(alt);
                }
            }
        }
        let blocks = RefAltCacheBlock::encode_reference_with_snps(&c.seq, &snp_opt);
        let len_u32 = u32::try_from(c.seq.len()).unwrap_or(0);
        out.push(IndexedChrom {
            name: c.name.clone(),
            flat_offset,
            ref_seq: c.seq.clone(),
            alt_seq,
            blocks,
        });
        flat_offset = flat_offset.saturating_add(len_u32);
    }
    out
}

type RawSeed = (u64, u8, u32, bool);

fn collect_genomic_syncmer_seeds(chroms: &[IndexedChrom]) -> Vec<RawSeed> {
    let mut all_seeds = Vec::new();
    for chr in chroms {
        if chr.ref_seq.len() < SYNCMER_K {
            continue;
        }
        let n_chunks = (chr.ref_seq.len() - SYNCMER_K + 1).div_ceil(EXACT_CHUNK_STRIDE);
        let chr_seeds: Vec<RawSeed> = (0..n_chunks)
            .into_par_iter()
            .flat_map_iter(|ci| {
                let start = ci * EXACT_CHUNK_STRIDE;
                let end = (start + CHUNK_LEN).min(chr.ref_seq.len());
                let is_last = ci + 1 == n_chunks;
                extract_chunk_seeds(
                    chr.flat_offset,
                    start,
                    is_last,
                    &chr.ref_seq[start..end],
                    &chr.alt_seq[start..end],
                )
            })
            .collect();
        all_seeds.extend(chr_seeds);
    }
    all_seeds
}

fn extract_chunk_seeds(
    flat_offset: u32,
    chunk_start: usize,
    is_last: bool,
    ref_slice: &[u8],
    alt_slice: &[u8],
) -> Vec<RawSeed> {
    let mut qual = [b'I'; CHUNK_LEN];
    for (q, &b) in qual[..ref_slice.len()].iter_mut().zip(ref_slice) {
        if !is_acgt(b) {
            *q = b'#';
        }
    }
    let mut out = Vec::with_capacity(24);
    let p_ref = PackedRead2Bit::from_ascii(ref_slice, &qual[..ref_slice.len()]);
    for sm in extract_2bit_syncmers(&p_ref) {
        let r = usize::from(sm.pos);
        if (r < EXACT_CHUNK_STRIDE || is_last)
            && let Ok(rel_u32) = u32::try_from(chunk_start + r)
        {
            let flat = flat_offset.saturating_add(rel_u32);
            if flat < VIRTUAL_COORD_BASE {
                out.push((sm.canonical_hash, 0, flat, sm.is_revcomp));
            }
        }
    }
    if alt_slice != ref_slice {
        let p_alt = PackedRead2Bit::from_ascii(alt_slice, &qual[..alt_slice.len()]);
        for sm in extract_2bit_syncmers(&p_alt) {
            let r = usize::from(sm.pos);
            if (r < EXACT_CHUNK_STRIDE || is_last)
                && let Ok(rel_u32) = u32::try_from(chunk_start + r)
            {
                let flat = flat_offset.saturating_add(rel_u32);
                let item = (sm.canonical_hash, 0, flat, sm.is_revcomp);
                if flat < VIRTUAL_COORD_BASE && !out.contains(&item) {
                    out.push(item);
                }
            }
        }
    }
    out
}

fn build_virtual_transcript_windows(
    chroms: &[IndexedChrom],
    transcripts: &[IndexTranscript],
) -> Vec<VirtualTranscriptWindow> {
    let mut windows = Vec::new();
    for tx in transcripts {
        if tx.exons.len() < 2 {
            continue;
        }
        if let Some(chr) = chroms.get(usize::from(tx.chrom_id)) {
            append_tx_spliced_windows(chr, tx, &mut windows);
        }
    }
    windows
}

fn append_tx_spliced_windows(
    chr: &IndexedChrom,
    tx: &IndexTranscript,
    out: &mut Vec<VirtualTranscriptWindow>,
) {
    let mut mrna_ref: Vec<u8> = Vec::new();
    let mut mrna_alt: Vec<u8> = Vec::new();
    let mut segs: Vec<(usize, u32, usize)> = Vec::new();

    for &(s, e) in &tx.exons {
        let su = s as usize;
        let eu = (e as usize).min(chr.ref_seq.len());
        if eu <= su {
            continue;
        }
        let off = mrna_ref.len();
        mrna_ref.extend_from_slice(&chr.ref_seq[su..eu]);
        mrna_alt.extend_from_slice(&chr.alt_seq[su..eu]);
        segs.push((off, s, eu - su));
    }
    if segs.len() < 2 || mrna_ref.len() < SYNCMER_K {
        return;
    }

    let step = MAX_TEMPLATE_LEN >> 1;
    let mut w_start = 0usize;
    while w_start < mrna_ref.len() {
        let w_end = (w_start + MAX_TEMPLATE_LEN).min(mrna_ref.len());
        let win_segs = slice_window_segments(&segs, w_start, w_end);
        if win_segs.len() >= 2 {
            out.push(VirtualTranscriptWindow {
                chrom_id: tx.chrom_id,
                strand: tx.strand,
                template: SplicedLocusTemplate::from_ref_alt_ascii(
                    &mrna_ref[w_start..w_end],
                    &mrna_alt[w_start..w_end],
                ),
                segments: win_segs,
            });
        }
        if w_end == mrna_ref.len() {
            break;
        }
        w_start += step;
    }
}

fn slice_window_segments(
    segs: &[(usize, u32, usize)],
    w_start: usize,
    w_end: usize,
) -> Vec<TemplateExonSeg> {
    let mut out = Vec::new();
    for &(seg_off, g_start, seg_len) in segs {
        let seg_end = seg_off + seg_len;
        let ov_s = seg_off.max(w_start);
        let ov_e = seg_end.min(w_end);
        if ov_e > ov_s {
            let tpl_offset = u16::try_from(ov_s - w_start).unwrap_or(0);
            let g_delta = u32::try_from(ov_s - seg_off).unwrap_or(0);
            let len = u16::try_from(ov_e - ov_s).unwrap_or(0);
            out.push(TemplateExonSeg {
                tpl_offset,
                genomic_start: g_start + g_delta,
                len,
            });
        }
    }
    out
}

fn collect_virtual_window_seeds(windows: &[VirtualTranscriptWindow]) -> Vec<RawSeed> {
    let mut seeds = Vec::new();
    for (w_idx, win) in windows.iter().enumerate() {
        let Ok(win_id) = u32::try_from(w_idx) else {
            break;
        };
        let tpl_len = usize::from(win.template.len);
        if tpl_len < SYNCMER_K {
            continue;
        }
        let n_chunks = (tpl_len - SYNCMER_K + 1).div_ceil(EXACT_CHUNK_STRIDE);
        for ci in 0..n_chunks {
            let start = ci * EXACT_CHUNK_STRIDE;
            let len = (tpl_len - start).min(CHUNK_LEN);
            let p_ref = decode_template_chunk(&win.template, start, len);
            for sm in extract_2bit_syncmers(&p_ref) {
                let r = usize::from(sm.pos);
                let tpl_pos = start + r;
                if (r < EXACT_CHUNK_STRIDE || ci + 1 == n_chunks)
                    && spans_virtual_junction(&win.segments, tpl_pos, SYNCMER_K)
                    && let Ok(tp_u16) = u16::try_from(tpl_pos)
                    && let Some(coord) = pack_virtual_coord(win_id, tp_u16)
                {
                    seeds.push((sm.canonical_hash, 0, coord, sm.is_revcomp));
                }
            }
        }
    }
    seeds
}

fn decode_template_chunk(tpl: &SplicedLocusTemplate, start: usize, len: usize) -> PackedRead2Bit {
    let mut seq = [b'A'; CHUNK_LEN];
    let qual = [b'I'; CHUNK_LEN];
    for (i, dst) in seq[..len].iter_mut().enumerate() {
        let p = start + i;
        let lo = (tpl.ref_lo[p >> 6] >> (p & 63)) & 1;
        let hi = (tpl.ref_hi[p >> 6] >> (p & 63)) & 1;
        *dst = match (hi << 1) | lo {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        };
    }
    PackedRead2Bit::from_ascii(&seq[..len], &qual[..len])
}

fn spans_virtual_junction(segs: &[TemplateExonSeg], pos: usize, k: usize) -> bool {
    let end = pos + k;
    segs.windows(2).any(|pair| {
        let boundary = usize::from(pair[1].tpl_offset);
        pos < boundary && end > boundary
    })
}

#[inline]
const fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}
