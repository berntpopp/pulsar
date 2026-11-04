//! End-to-end Variant-Aware Spliced Aligner (`VariantSplicedIndex` + RY-binned execution).

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::aligner_exec::{
    AlignBatchSummary, AlignConfig, CalledVariant, FragmentLocus, MAX_SEED_OCCURRENCES,
    VariantClassification, align_pair_mates, align_paired_batch, align_paired_reads_any_len,
};
pub use crate::aligner_long::{
    LongReadAlignment, align_long_batch, align_long_batch_with_phasing, align_long_read,
};
pub use crate::aligner_verify::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
pub use crate::index::{
    MAX_OVERFLOW_INDEX, MAX_TAG_REPEAT_COPIES, PulsarHashIndex, RefAltCacheBlock,
    build_hash_index_from_seed_chunks, probe_query_checked, try_build_hash_index_from_seed_chunks,
    try_cap_high_copy_tag_repeats,
};
pub use crate::realign::{
    MAX_SCALED_GENOME_BP, MAX_TEMPLATE_LEN, SplicedLocusTemplate, align_tiled_short_read,
    compute_coord_shift, merge_tiled_mate_alignments, scale_flat_coord, split_into_packed_tiles,
    unscale_flat_coord,
};
use crate::seq::{PackedRead2Bit, SYNCMER_K, extract_2bit_syncmers, scan_ascii_syncmers_into};
use crate::splicing::SpliceStrand;

/// Maximum number of contigs supported by `u8` `chrom_id` indexing (`255`).
pub const MAX_INDEX_CONTIGS: usize = 255;

/// Flat coordinates in `[0, VIRTUAL_COORD_BASE)` map to concatenated contigs (`<= 3.355 Gbp`);
/// `[VIRTUAL_COORD_BASE, 0xF000_0000)` encodes `(win_id << 9) | tpl_pos` (`< SENTINEL_NIBBLE_MASK`).
pub const VIRTUAL_COORD_BASE: u32 = 0xC800_0000;
const MAX_VIRTUAL_WINDOWS: u32 = (0xF000_0000 - VIRTUAL_COORD_BASE) >> 9;
const GENOMIC_SLAB_STRIDE: usize = 65_536;
const VWIN_CHUNK_LEN: usize = 192;
const VWIN_CHUNK_STRIDE: usize = VWIN_CHUNK_LEN - SYNCMER_K;
const VWIN_HALF: usize = MAX_TEMPLATE_LEN >> 1; // 160-bp canonical flank per junction side

/// Error returned when an index capacity or seed-repeat cap is exceeded.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IndexLimitError {
    OverflowChainExhausted {
        index: u32,
        max: u32,
    },
    TooManyContigs {
        count: usize,
        max: usize,
    },
    FlatCoordOverflow {
        contig: String,
        next_offset: u64,
        max: u32,
    },
    TagRepeatCapExceeded {
        tag: u64,
        count: usize,
        max: usize,
    },
    SeedOccurrenceCapExceeded {
        hash: u64,
        hits: usize,
        max: usize,
    },
    ReadTooLong {
        len: usize,
        max: usize,
    },
}

impl core::fmt::Display for IndexLimitError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl core::error::Error for IndexLimitError {}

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

/// Contiguous exonic segment inside a `<= 320`-bp [`VirtualTranscriptWindow`].
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct TemplateExonSeg {
    pub tpl_offset: u16,
    pub genomic_start: u32,
    pub len: u16,
}

/// Pre-synthesized `<= 320`-bp mature-mRNA [`SplicedLocusTemplate`] spanning `>= 1` GTF intron.
#[derive(Debug, Clone)]
pub struct VirtualTranscriptWindow {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub template: SplicedLocusTemplate,
    pub segments: Vec<TemplateExonSeg>,
}

/// Per-chromosome dual-allele sequence, 64B `RefAltCacheBlock` array, and sorted GTF splice sites.
#[derive(Debug, Clone)]
pub struct IndexedChrom {
    pub name: String,
    pub flat_offset: u32,
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub blocks: Vec<RefAltCacheBlock>,
    /// Sorted `(donor_pos, acceptor_pos, strand)` from GTF transcripts.
    pub annotated_donors: Vec<(u32, u32, SpliceStrand)>,
    /// Sorted `(acceptor_pos, donor_pos, strand)` from GTF transcripts.
    pub annotated_acceptors: Vec<(u32, u32, SpliceStrand)>,
}

impl IndexedChrom {
    /// Borrow the VCF-ALT sequence bytes (falling back to `ref_seq` when `alt_seq` is empty).
    #[inline]
    #[must_use]
    pub(crate) fn alt_bytes(&self) -> &[u8] {
        if self.alt_seq.is_empty() {
            &self.ref_seq
        } else {
            &self.alt_seq
        }
    }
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
    /// Fallibly build a [`VariantSplicedIndex`], returning [`IndexLimitError`] if contig or coordinate limits are exceeded.
    pub fn try_build(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
    ) -> Result<Self, IndexLimitError> {
        let mut chroms = try_build_indexed_chroms(contigs, snps)?;
        populate_annotated_junction_tables(&mut chroms, transcripts);
        let virtual_windows = build_virtual_transcript_windows(&chroms, transcripts);
        let vwin_seeds = collect_virtual_window_seeds(&virtual_windows);
        let mut seed_chunks = collect_genomic_syncmer_seeds(&chroms);
        if !vwin_seeds.is_empty() {
            seed_chunks.push(vwin_seeds);
        }
        let total_seeds: usize = seed_chunks.iter().map(Vec::len).sum();
        let target_buckets = total_seeds.div_ceil(4).next_power_of_two().max(64);
        let bucket_bits = target_buckets.trailing_zeros().clamp(6, 28);
        let hash_index = try_build_hash_index_from_seed_chunks(seed_chunks, bucket_bits)?;
        Ok(Self {
            chroms,
            virtual_windows,
            hash_index,
            total_seeds,
        })
    }

    /// Construct a [`VariantSplicedIndex`] from a prebuilt [`PulsarHashIndex`] without re-indexing (`#81`).
    pub fn try_from_prebuilt_hash(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
        hash_index: PulsarHashIndex,
        total_seeds: usize,
    ) -> Result<Self, IndexLimitError> {
        if hash_index.primary.len() < 64 || !hash_index.primary.len().is_power_of_two() {
            return Err(IndexLimitError::OverflowChainExhausted { index: 0, max: 64 });
        }
        let mut chroms = try_build_indexed_chroms(contigs, snps)?;
        populate_annotated_junction_tables(&mut chroms, transcripts);
        let virtual_windows = build_virtual_transcript_windows(&chroms, transcripts);
        Ok(Self {
            chroms,
            virtual_windows,
            hash_index,
            total_seeds,
        })
    }

    /// Build a [`VariantSplicedIndex`] from reference contigs, VCF SNPs, and GTF transcripts.
    #[must_use]
    pub fn build(contigs: &[IndexContig], snps: &[IndexSnp], txs: &[IndexTranscript]) -> Self {
        let res = Self::try_build(contigs, snps, txs);
        assert!(res.is_ok(), "VariantSplicedIndex::build limit: {res:?}");
        res.unwrap_or_else(|_| Self {
            chroms: Vec::new(),
            virtual_windows: Vec::new(),
            hash_index: PulsarHashIndex {
                primary: Vec::new(),
                overflow: Vec::new(),
            },
            total_seeds: 0,
        })
    }

    /// Return `true` when the index represents a full mammalian genome (`> 50M` syncmer seeds).
    #[inline]
    #[must_use]
    pub const fn is_whole_genome(&self) -> bool {
        self.total_seeds > 50_000_000
    }

    /// Resolve a genomic `flat_coord` (`< VIRTUAL_COORD_BASE`) into `(chrom_id, pos_0b)`.
    #[inline]
    #[must_use]
    pub fn resolve_genomic_coord(&self, flat_coord: u32) -> Option<(u8, u32)> {
        if flat_coord >= VIRTUAL_COORD_BASE || self.chroms.is_empty() {
            return None;
        }
        if self.chroms.len() == 1 {
            let chr = &self.chroms[0];
            return ((flat_coord as usize) < chr.ref_seq.len()).then_some((0, flat_coord));
        }
        let idx = self
            .chroms
            .partition_point(|c| c.flat_offset <= flat_coord)
            .saturating_sub(1);
        let chr = &self.chroms[idx];
        let rel = flat_coord - chr.flat_offset;
        ((rel as usize) < chr.ref_seq.len())
            .then(|| u8::try_from(idx).ok().map(|cid| (cid, rel)))
            .flatten()
    }

    /// Synthesize a genomic `<= 320`-bp [`SplicedLocusTemplate`] starting at `genomic_start` in `O(1)`.
    #[inline]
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
        let mut tpl = SplicedLocusTemplate::from_cache_blocks(&chr.blocks, start, end - start);
        for (i, &b) in chr.ref_seq[start..end].iter().enumerate() {
            if !is_acgt(b) {
                tpl.valid_mask[i >> 6] &= !(1u64 << (i & 63));
            }
        }
        Some((tpl, start_u32))
    }
}

#[inline]
pub(crate) const fn pack_virtual_coord(win_id: u32, tpl_pos: u16) -> Option<u32> {
    if win_id >= MAX_VIRTUAL_WINDOWS || tpl_pos >= 512 {
        return None;
    }
    Some(VIRTUAL_COORD_BASE | (win_id << 9) | (tpl_pos as u32))
}

#[inline]
pub(crate) const fn unpack_virtual_coord(coord: u32) -> (u32, u16) {
    let raw = coord - VIRTUAL_COORD_BASE;
    (raw >> 9, (raw & 0x1FF) as u16)
}

/// Validate that `contig_lengths` (`(name, bp_len)`) fit within [`MAX_INDEX_CONTIGS`] and [`VIRTUAL_COORD_BASE`].
pub fn validate_contig_limits(contig_lengths: &[(&str, usize)]) -> Result<(), IndexLimitError> {
    if contig_lengths.len() > MAX_INDEX_CONTIGS {
        return Err(IndexLimitError::TooManyContigs {
            count: contig_lengths.len(),
            max: MAX_INDEX_CONTIGS,
        });
    }
    let mut flat_offset = 0u64;
    for &(name, len) in contig_lengths {
        let next_offset = flat_offset + (len as u64);
        if next_offset >= u64::from(VIRTUAL_COORD_BASE) {
            return Err(IndexLimitError::FlatCoordOverflow {
                contig: name.to_owned(),
                next_offset,
                max: VIRTUAL_COORD_BASE,
            });
        }
        flat_offset = next_offset;
    }
    Ok(())
}

fn try_build_indexed_chroms(
    contigs: &[IndexContig],
    snps: &[IndexSnp],
) -> Result<Vec<IndexedChrom>, IndexLimitError> {
    let specs: Vec<(&str, usize)> = contigs
        .iter()
        .map(|c| (c.name.as_str(), c.seq.len()))
        .collect();
    validate_contig_limits(&specs)?;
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
        let chrom_id = u8::try_from(idx).unwrap_or(0);
        let len_u32 = u32::try_from(c.seq.len()).unwrap_or(VIRTUAL_COORD_BASE);
        let alt_seq = match snp_map.get(&chrom_id) {
            Some(list) if list.iter().any(|&(pos, _)| (pos as usize) < c.seq.len()) => {
                let mut alt = c.seq.clone();
                for &(pos, alt_b) in list {
                    let p = pos as usize;
                    if p < c.seq.len() && is_acgt(c.seq[p]) && is_acgt(alt_b) {
                        alt[p] = alt_b;
                    }
                }
                alt
            }
            _ => Vec::new(),
        };
        let alt_slice = if alt_seq.is_empty() { &c.seq } else { &alt_seq };
        let blocks = RefAltCacheBlock::encode_ref_alt_slices(&c.seq, alt_slice);
        out.push(IndexedChrom {
            name: c.name.clone(),
            flat_offset,
            ref_seq: c.seq.clone(),
            alt_seq,
            blocks,
            annotated_donors: Vec::new(),
            annotated_acceptors: Vec::new(),
        });
        flat_offset += len_u32;
    }
    Ok(out)
}

fn populate_annotated_junction_tables(chroms: &mut [IndexedChrom], txs: &[IndexTranscript]) {
    for tx in txs {
        let Some(chr) = chroms.get_mut(usize::from(tx.chrom_id)) else {
            continue;
        };
        for pair in tx.exons.windows(2) {
            let (d, a) = (pair[0].1, pair[1].0);
            if d < a && (a as usize) <= chr.ref_seq.len() {
                chr.annotated_donors.push((d, a, tx.strand));
                chr.annotated_acceptors.push((a, d, tx.strand));
            }
        }
    }
    for chr in chroms {
        chr.annotated_donors
            .sort_unstable_by_key(|&(d, a, s)| (d, a, s as u8));
        chr.annotated_donors
            .dedup_by(|a, b| a.0 == b.0 && a.1 == b.1 && a.2 == b.2);
        chr.annotated_acceptors
            .sort_unstable_by_key(|&(a, d, s)| (a, d, s as u8));
        chr.annotated_acceptors
            .dedup_by(|a, b| a.0 == b.0 && a.1 == b.1 && a.2 == b.2);
    }
}

type RawSeed = (u64, u8, u32, bool);

fn collect_genomic_syncmer_seeds(chroms: &[IndexedChrom]) -> Vec<Vec<RawSeed>> {
    let mut seed_chunks = Vec::with_capacity(chroms.len() + 1);
    for chr in chroms {
        if chr.ref_seq.len() < SYNCMER_K {
            continue;
        }
        let max_starts = chr.ref_seq.len() - SYNCMER_K + 1;
        let n_slabs = max_starts.div_ceil(GENOMIC_SLAB_STRIDE);
        let slab_vecs: Vec<Vec<RawSeed>> = (0..n_slabs)
            .into_par_iter()
            .map(|si| extract_slab_seeds(chr, si * GENOMIC_SLAB_STRIDE, max_starts))
            .collect();
        seed_chunks.push(slab_vecs.into_iter().flatten().collect());
    }
    seed_chunks
}

fn extract_slab_seeds(chr: &IndexedChrom, start: usize, max_starts: usize) -> Vec<RawSeed> {
    let emit_limit = GENOMIC_SLAB_STRIDE.min(max_starts - start);
    let end = (start + emit_limit + SYNCMER_K - 1).min(chr.ref_seq.len());
    let ref_slice = &chr.ref_seq[start..end];
    let flat_base = chr
        .flat_offset
        .saturating_add(u32::try_from(start).unwrap_or(0));

    let mut out = Vec::with_capacity((emit_limit >> 2) + 16);
    scan_ascii_syncmers_into(
        ref_slice,
        emit_limit,
        flat_base,
        VIRTUAL_COORD_BASE,
        &mut out,
    );

    if !chr.alt_seq.is_empty() {
        let alt_slice = &chr.alt_seq[start..end];
        if alt_slice != ref_slice {
            let mut alt_raw = Vec::new();
            scan_ascii_syncmers_into(
                alt_slice,
                emit_limit,
                flat_base,
                VIRTUAL_COORD_BASE,
                &mut alt_raw,
            );
            for item in alt_raw {
                let rel = (item.2 - flat_base) as usize;
                if rel + SYNCMER_K <= ref_slice.len()
                    && alt_slice[rel..rel + SYNCMER_K] != ref_slice[rel..rel + SYNCMER_K]
                {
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
    if chroms.is_empty() || transcripts.is_empty() {
        return Vec::new();
    }
    let mut by_chr: Vec<Vec<&IndexTranscript>> = vec![Vec::new(); chroms.len()];
    for tx in transcripts {
        if tx.exons.len() >= 2
            && let Some(bucket) = by_chr.get_mut(usize::from(tx.chrom_id))
        {
            bucket.push(tx);
        }
    }
    let chr_wins: Vec<Vec<VirtualTranscriptWindow>> = chroms
        .par_iter()
        .zip(by_chr.par_iter())
        .map(|(chr, txs)| {
            let mut local = Vec::new();
            let mut seen: FxHashSet<(u8, SpliceStrand, Vec<TemplateExonSeg>)> =
                FxHashSet::default();
            for &tx in txs {
                append_tx_spliced_windows(chr, tx, &mut seen, &mut local);
            }
            local
        })
        .collect();
    chr_wins
        .into_iter()
        .flatten()
        .take(MAX_VIRTUAL_WINDOWS as usize)
        .collect()
}

fn append_tx_spliced_windows(
    chr: &IndexedChrom,
    tx: &IndexTranscript,
    seen: &mut FxHashSet<(u8, SpliceStrand, Vec<TemplateExonSeg>)>,
    out: &mut Vec<VirtualTranscriptWindow>,
) {
    let chr_len = chr.ref_seq.len();
    let mut raw: Vec<(usize, usize)> = tx
        .exons
        .iter()
        .filter_map(|&(s, e)| {
            let su = s as usize;
            let eu = (e as usize).min(chr_len);
            (eu > su).then_some((su, eu))
        })
        .collect();
    if raw.len() < 2 {
        return;
    }
    raw[0].0 = raw[0].0.min(raw[0].1.saturating_sub(VWIN_HALF));
    if let Some(last) = raw.last_mut() {
        last.1 = last.1.max((last.0 + VWIN_HALF).min(chr_len));
    }

    let mut segs: Vec<(usize, u32, usize)> = Vec::with_capacity(raw.len());
    let mut mrna_len = 0usize;
    for (su, eu) in raw {
        let len = eu - su;
        segs.push((mrna_len, u32::try_from(su).unwrap_or(0), len));
        mrna_len += len;
    }
    if mrna_len < SYNCMER_K {
        return;
    }

    for &(j_off, _, _) in &segs[1..] {
        let w_start = j_off.saturating_sub(VWIN_HALF);
        let w_end = (j_off + VWIN_HALF).min(mrna_len);
        let win_segs = slice_window_segments(&segs, w_start, w_end);
        if win_segs.len() >= 2 && seen.insert((tx.chrom_id, tx.strand, win_segs.clone())) {
            out.push(VirtualTranscriptWindow {
                chrom_id: tx.chrom_id,
                strand: tx.strand,
                template: build_segments_template(chr, &win_segs),
                segments: win_segs,
            });
        }
    }
}

fn build_segments_template(chr: &IndexedChrom, segs: &[TemplateExonSeg]) -> SplicedLocusTemplate {
    let mut mrna_ref = [0u8; MAX_TEMPLATE_LEN];
    let mut mrna_alt = [0u8; MAX_TEMPLATE_LEN];
    let mut cur = 0usize;
    for seg in segs {
        let su = seg.genomic_start as usize;
        let len = usize::from(seg.len).min(MAX_TEMPLATE_LEN.saturating_sub(cur));
        let eu = (su + len).min(chr.ref_seq.len());
        let copy_len = eu.saturating_sub(su);
        mrna_ref[cur..cur + copy_len].copy_from_slice(&chr.ref_seq[su..eu]);
        mrna_alt[cur..cur + copy_len].copy_from_slice(&chr.alt_bytes()[su..eu]);
        cur += copy_len;
    }
    SplicedLocusTemplate::from_ref_alt_ascii(&mrna_ref[..cur], &mrna_alt[..cur])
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
    let chunk_vecs: Vec<Vec<RawSeed>> = windows
        .par_chunks(1_024)
        .enumerate()
        .map(|(c_idx, chunk)| {
            let base = c_idx * 1_024;
            let mut local = Vec::with_capacity(chunk.len() * 6);
            for (off, win) in chunk.iter().enumerate() {
                if let Ok(win_id) = u32::try_from(base + off) {
                    collect_single_window_seeds(win, win_id, &mut local);
                }
            }
            local
        })
        .collect();
    chunk_vecs.into_iter().flatten().collect()
}

fn collect_single_window_seeds(
    win: &VirtualTranscriptWindow,
    win_id: u32,
    seeds: &mut Vec<RawSeed>,
) {
    let tpl_len = usize::from(win.template.len);
    if tpl_len < SYNCMER_K {
        return;
    }
    let has_alt =
        win.template.alt_lo != win.template.ref_lo || win.template.alt_hi != win.template.ref_hi;
    let n_chunks = (tpl_len - SYNCMER_K + 1).div_ceil(VWIN_CHUNK_STRIDE);
    for ci in 0..n_chunks {
        let start = ci * VWIN_CHUNK_STRIDE;
        let len = (tpl_len - start).min(VWIN_CHUNK_LEN);
        let is_last = ci + 1 == n_chunks;
        append_vwin_chunk_seeds(win, win_id, (start, len, is_last), false, seeds);
        if has_alt {
            append_vwin_chunk_seeds(win, win_id, (start, len, is_last), true, seeds);
        }
    }
}

fn append_vwin_chunk_seeds(
    win: &VirtualTranscriptWindow,
    win_id: u32,
    chunk: (usize, usize, bool),
    use_alt: bool,
    seeds: &mut Vec<RawSeed>,
) {
    let (start, len, is_last) = chunk;
    let packed = decode_template_chunk(&win.template, start, len, use_alt);
    for sm in extract_2bit_syncmers(&packed) {
        let r = usize::from(sm.pos);
        let tpl_pos = start + r;
        if (r < VWIN_CHUNK_STRIDE || is_last)
            && spans_virtual_junction(&win.segments, tpl_pos, SYNCMER_K)
            && (!use_alt || template_has_snp_in(&win.template, tpl_pos, SYNCMER_K))
            && let Ok(tp_u16) = u16::try_from(tpl_pos)
            && let Some(coord) = pack_virtual_coord(win_id, tp_u16)
        {
            seeds.push((sm.canonical_hash, 0, coord, sm.is_revcomp));
        }
    }
}

fn template_has_snp_in(tpl: &SplicedLocusTemplate, start: usize, len: usize) -> bool {
    let mask = (1u64 << len) - 1;
    let dl = (SplicedLocusTemplate::extract_u64(&tpl.ref_lo, start)
        ^ SplicedLocusTemplate::extract_u64(&tpl.alt_lo, start))
        & mask;
    let dh = (SplicedLocusTemplate::extract_u64(&tpl.ref_hi, start)
        ^ SplicedLocusTemplate::extract_u64(&tpl.alt_hi, start))
        & mask;
    (dl | dh) != 0
}

fn decode_template_chunk(
    tpl: &SplicedLocusTemplate,
    start: usize,
    len: usize,
    use_alt: bool,
) -> PackedRead2Bit {
    let (planes_lo, planes_hi) = if use_alt {
        (&tpl.alt_lo, &tpl.alt_hi)
    } else {
        (&tpl.ref_lo, &tpl.ref_hi)
    };
    let (mut seq_lo, mut seq_hi, mut hq_mask, mut n_mask) =
        ([0u64; 3], [0u64; 3], [0u64; 3], [0u64; 3]);
    for w in 0..3 {
        let valid = len.saturating_sub(w * 64).min(64);
        if valid == 0 {
            break;
        }
        let mask = u64::MAX >> (64 - valid);
        seq_lo[w] = SplicedLocusTemplate::extract_u64(planes_lo, start + w * 64) & mask;
        seq_hi[w] = SplicedLocusTemplate::extract_u64(planes_hi, start + w * 64) & mask;
        hq_mask[w] = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, start + w * 64) & mask;
        n_mask[w] = (!hq_mask[w]) & mask;
    }
    #[expect(clippy::cast_possible_truncation, reason = "len <= 192 fits in u8")]
    PackedRead2Bit {
        seq_lo,
        seq_hi,
        hq_mask,
        n_mask,
        len: len as u8,
    }
}

fn spans_virtual_junction(segs: &[TemplateExonSeg], pos: usize, k: usize) -> bool {
    let Some(s1) = segs.get(1) else { return false };
    let end = pos + k;
    let c = segs
        .iter()
        .find(|s| usize::from(s.tpl_offset) == VWIN_HALF)
        .map_or(usize::from(s1.tpl_offset), |_| VWIN_HALF);
    (end + 96 >= c && pos <= c + 96)
        || segs[1..]
            .iter()
            .any(|s| (pos + 1..end).contains(&usize::from(s.tpl_offset)))
}

#[inline]
pub(crate) const fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}
