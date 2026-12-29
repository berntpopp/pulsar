//! End-to-end Variant-Aware Spliced Aligner (`VariantSplicedIndex` + streaming execution).
// loc-allow: index types and limits, and the variant-aware index build

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::aligner_exec::{
    AlignBatchSummary, AlignConfig, CalledVariant, FragmentLocus, MAX_SEED_OCCURRENCES,
    PairedStreamState, VariantClassification, align_pair_mates,
};
pub use crate::aligner_long::{
    LongReadAlignment, align_long_batch, align_long_batch_with_phasing, align_long_read,
};
use crate::aligner_mate::{build_n_runs, build_segments_template, slice_window_segments_into};
pub use crate::aligner_verify::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
pub use crate::index::{
    MAX_OVERFLOW_INDEX, MAX_TAG_REPEAT_COPIES, PulsarHashIndexView, RefAltCacheBlock,
    compute_num_buckets_log2, try_cap_high_copy_tag_repeats,
};
use crate::index::{
    PulsarHashRecord, SeedShardSlab, build_merged_exons_by_chrom, hash_index_scatter_params,
    scatter_seed_chunk, thin_non_exonic_seeds,
};
use crate::index_dense::{
    DenseHashIndex, finish_dense_hash_index_from_slabs, validate_dense_hash_index,
};
use crate::realign::collect_single_window_seeds;
pub use crate::realign::{
    MAX_TEMPLATE_LEN, SplicedLocusTemplate, align_tiled_short_read, merge_tiled_mate_alignments,
    split_into_packed_tiles,
};
use crate::ref_planes::ChromPlanes;
use crate::seq::{SYNCMER_K, scan_ascii_syncmers_into};
use crate::splicing::SpliceStrand;

/// Maximum number of contigs supported by `u8` `chrom_id` indexing (`255`).
pub const MAX_INDEX_CONTIGS: usize = 255;

/// Flat coordinates in `[0, VIRTUAL_COORD_BASE)` map to concatenated contigs (`<= 3.355 Gbp`);
/// `[VIRTUAL_COORD_BASE, 0xF000_0000)` encodes `(win_id << 9) | tpl_pos` (`< SENTINEL_NIBBLE_MASK`).
pub const VIRTUAL_COORD_BASE: u32 = 0xC800_0000;
pub(crate) const MAX_VIRTUAL_WINDOWS: u32 = (0xF000_0000 - VIRTUAL_COORD_BASE) >> 9;
const GENOMIC_SLAB_STRIDE: usize = 65_536;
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
    /// GTF exon-junction windows beyond the seed coordinate space.
    TooManyJunctionWindows {
        count: usize,
        max: usize,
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
        match self {
            Self::TooManyContigs { count, max } => write!(
                f,
                "the reference has {count} contigs, at most {max} are supported: keep only the \
                 chromosomes you need (e.g. `samtools faidx genome.fa chr1 chr2 ... > sub.fa`), or \
                 use --primary-only, which drops contigs named with '_', 'HLA-' or 'EBV'"
            ),
            Self::FlatCoordOverflow {
                contig,
                next_offset,
                max,
            } => write!(
                f,
                "the reference is too long: {next_offset} bp up to and including contig '{contig}', \
                 less than {max} bp in total are supported: remove contigs, or use --primary-only, \
                 which drops contigs named with '_', 'HLA-' or 'EBV'"
            ),
            Self::TooManyJunctionWindows { count, max } => write!(
                f,
                "the GTF gives {count} distinct exon-junction windows, at most {max} are supported: \
                 use a smaller annotation (e.g. only the basic or canonical transcripts)"
            ),
            other => write!(f, "{other:?}"),
        }
    }
}

impl core::error::Error for IndexLimitError {}

/// Bit-7 flag (`0x80`) on [`IndexSnp::alt_base`] marking a homozygous-ALT (`1/1`) SNP site.
pub const HOM_ALT_FLAG: u8 = 0x80;

/// Input reference chromosome for [`VariantSplicedIndex::build`].
#[derive(Debug, Clone)]
pub struct IndexContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Input biallelic VCF SNP (`0`-based coordinate) for [`VariantSplicedIndex::build`]. `alt_base & 0x80 != 0` marks a homozygous-ALT `1/1` SNP; `(alt_base & 0x40) == 0` marks an unphased `0/1` het SNP.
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

/// Per-chromosome dual-allele sequence, 2-bit [`ChromPlanes`], and sorted GTF splice sites.
#[derive(Debug, Default, Clone)]
pub struct IndexedChrom {
    pub name: String,
    pub flat_offset: u32,
    pub ref_seq: Vec<u8>,
    /// Sorted `(pos_0b, alt_base)` sparse VCF ALT bases (lowercase marks H2 phased ALT).
    pub alt_bases: Vec<(u32, u8)>,
    /// REF / ALT match planes. At a site of [`Self::alt2_bases`] the REF plane holds the second ALT.
    pub blocks: ChromPlanes,
    /// Sorted `(pos_0b, ALT2)` of tri-allelic (`1/2`) sites. Alignment matches either ALT there, so
    /// REF-relative counts have to look at the read base (`count_triallelic`).
    pub alt2_bases: Vec<(u32, u8)>,
    /// Sorted `(donor_pos, acceptor_pos, strand)` from GTF transcripts.
    pub annotated_donors: Vec<(u32, u32, SpliceStrand)>,
    /// Sorted `(acceptor_pos, donor_pos, strand)` from GTF transcripts.
    pub annotated_acceptors: Vec<(u32, u32, SpliceStrand)>,
    /// Sample-learned novel junctions, same layout as `annotated_*` (`junction_learn`; never persisted).
    pub learned_donors: Vec<(u32, u32, SpliceStrand)>,
    pub learned_acceptors: Vec<(u32, u32, SpliceStrand)>,
    /// Sorted, deduplicated 0-based heterozygous SNP positions.
    pub het_snps: Vec<u32>,
    /// Sorted, deduplicated 0-based homozygous alternate (`1/1`) SNP positions.
    pub hom_alt_snps: Vec<u32>,
    /// Sorted 0-based unphased (`0/1`) het SNPs: stored ALT-on-H1 for alignment, but their H1/H2
    /// orientation is unknown, so gene ASE uses them only as single-site evidence.
    pub unphased_het_snps: Vec<u32>,
    /// Sorted `(pos_0b, PS)` of phased het SNPs with a VCF `FORMAT/PS`; absent = phase set 1.
    pub het_phase_sets: Vec<(u32, u32)>,
    /// Sorted `(pos_0b, base)` second ALT of `1/2` het SNPs, carried by the haplotype opposite to
    /// the one of `alt_bases`; set with the phasing, read by ASE only.
    pub het_second_alts: Vec<(u32, u8)>,
    /// Sorted sites from `--vcf` rows without a genotype: index alleles, but no known hets, so no ASE.
    pub ungenotyped_snps: Vec<u32>,
    /// Sorted half-open `[start, end)` runs of non-ACGT/N bases in `ref_seq`.
    pub n_runs: Vec<(u32, u32)>,
    /// `GA4GH` `@SQ DS:` curie stored in the `.pidx` metadata; `None` = compute from `ref_seq`.
    pub sq_curie: Option<String>,
}

impl IndexedChrom {
    /// Return `true` iff this contig carries at least one indexed VCF ALT base.
    #[inline]
    #[must_use]
    pub const fn has_alt(&self) -> bool {
        !self.alt_bases.is_empty()
    }

    /// Return the VCF ALT byte at `pos` (preserving H2 lowercase phase bit), falling back to `ref_seq[pos]`.
    #[inline]
    #[must_use]
    pub fn alt_base_at(&self, pos: usize) -> Option<u8> {
        let rb = *self.ref_seq.get(pos)?;
        if self.alt_bases.is_empty() {
            return Some(rb);
        }
        let Ok(p) = u32::try_from(pos) else {
            return Some(rb);
        };
        match self.alt_bases.binary_search_by_key(&p, |&(x, _)| x) {
            Ok(i) => Some(self.alt_bases[i].1),
            Err(_) => Some(rb),
        }
    }

    /// Copy `ref_seq[start..start + dst.len()]` into `dst` and overlay any sparse VCF ALT bases.
    #[inline]
    pub(crate) fn copy_alt_slice(&self, start: usize, dst: &mut [u8]) {
        dst.copy_from_slice(&self.ref_seq[start..start + dst.len()]);
        self.patch_alt_slice(start, dst);
    }

    /// Overlay sparse VCF ALT bases in `[start, start + dst.len())` onto `dst` (initialized to `ref_seq`).
    #[inline]
    pub(crate) fn patch_alt_slice(&self, start: usize, dst: &mut [u8]) {
        if self.alt_bases.is_empty() || dst.is_empty() {
            return;
        }
        let Ok(lo_p) = u32::try_from(start) else {
            return;
        };
        let hi_p = lo_p.saturating_add(u32::try_from(dst.len()).unwrap_or(u32::MAX));
        let idx = self.alt_bases.partition_point(|&(p, _)| p < lo_p);
        for &(p, b) in &self.alt_bases[idx..] {
            if p >= hi_p {
                break;
            }
            dst[(p - lo_p) as usize] = b;
        }
    }

    /// Return `true` iff any sparse VCF ALT base falls in `[start, end)`.
    #[inline]
    pub(crate) fn alt_window_has_diff(&self, start: usize, end: usize) -> bool {
        if self.alt_bases.is_empty() || start >= end {
            return false;
        }
        let Ok(lo_p) = u32::try_from(start) else {
            return false;
        };
        let hi_p = u32::try_from(end).unwrap_or(u32::MAX);
        let idx = self.alt_bases.partition_point(|&(p, _)| p < lo_p);
        self.alt_bases.get(idx).is_some_and(|&(p, _)| p < hi_p)
    }
}

/// Complete in-memory Variant-Aware Spliced Index.
#[derive(Debug)]
pub struct VariantSplicedIndex {
    pub chroms: Vec<IndexedChrom>,
    pub virtual_windows: Vec<VirtualTranscriptWindow>,
    pub hash_index: DenseHashIndex,
    pub total_seeds: usize,
    pub long_seeds: Option<crate::aligner_long_seed::LongSeedIndex>,
}

impl VariantSplicedIndex {
    /// Fallibly build a [`VariantSplicedIndex`], returning [`IndexLimitError`] if contig or coordinate limits are exceeded.
    pub fn try_build(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
    ) -> Result<Self, IndexLimitError> {
        Self::try_build_owned_with_mode(contigs.to_vec(), snps, transcripts, false)
    }

    /// Fallibly build a [`VariantSplicedIndex`] consuming owned [`IndexContig`]s with optional `low_mem` seed thinning:
    /// about half the seeds more than 512 bp from an annotated exon are left out, so reads there, above
    /// all in repeats, can align differently than with the full index.
    pub fn try_build_owned_with_mode(
        contigs: Vec<IndexContig>,
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
        low_mem: bool,
    ) -> Result<Self, IndexLimitError> {
        Self::try_build_owned_inner(contigs, snps, transcripts, (low_mem, false))
    }

    /// Fallibly build a long-read [`VariantSplicedIndex`] skipping short-read 2-bit reference planes.
    pub fn try_build_owned_long(
        contigs: Vec<IndexContig>,
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
        low_mem: bool,
    ) -> Result<Self, IndexLimitError> {
        Self::try_build_owned_inner(contigs, snps, transcripts, (low_mem, true))
    }

    fn try_build_owned_inner(
        contigs: Vec<IndexContig>,
        snps: &[IndexSnp],
        transcripts: &[IndexTranscript],
        (low_mem, skip_blocks): (bool, bool),
    ) -> Result<Self, IndexLimitError> {
        let plan = if skip_blocks {
            BlockPlan::Skip
        } else {
            BlockPlan::Encode
        };
        let mut chroms = try_build_indexed_chroms(contigs, snps, plan)?;
        populate_annotated_junction_tables(&mut chroms, transcripts);
        let virtual_windows = build_virtual_transcript_windows(&chroms, transcripts)?;
        let total_ref_bp: usize = chroms.iter().map(|c| c.ref_seq.len()).sum();
        let div = if low_mem { 14 } else { 7 };
        let est_seeds = total_ref_bp.div_ceil(div) + snps.len() * 4 + virtual_windows.len() * 6;
        let bucket_bits = compute_num_buckets_log2(est_seeds);
        let (mask, local_bits, sharded) = hash_index_scatter_params(est_seeds, bucket_bits);
        let exons_by_chr = build_merged_exons_by_chrom(chroms.len(), transcripts, low_mem);
        let slabs = map_seed_batches(&chroms, &virtual_windows, &exons_by_chr, |raw| {
            scatter_seed_chunk(raw, mask, local_bits)
        });
        let total_seeds: usize = slabs.iter().map(SeedShardSlab::len).sum();
        let hash_index = finish_dense_hash_index_from_slabs(slabs, bucket_bits, sharded)?;
        Ok(Self {
            chroms,
            virtual_windows,
            hash_index,
            total_seeds,
            long_seeds: None,
        })
    }

    /// Construct a [`VariantSplicedIndex`] from a prebuilt [`DenseHashIndex`] without re-indexing (`#81`).
    pub fn try_from_prebuilt_hash(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        txs: &[IndexTranscript],
        hash_index: DenseHashIndex,
        total_seeds: usize,
    ) -> Result<Self, IndexLimitError> {
        Self::try_from_prebuilt_owned(
            contigs.to_vec(),
            (snps, txs),
            (hash_index, total_seeds),
            None,
        )
    }

    /// Construct a [`VariantSplicedIndex`] from a prebuilt [`DenseHashIndex`] and optional [`RefAltCacheBlock`]s (`#295`).
    #[expect(
        clippy::too_many_arguments,
        reason = "prebuilt hash + optional mmap blocks constructor"
    )]
    pub fn try_from_prebuilt_hash_and_blocks(
        contigs: &[IndexContig],
        snps: &[IndexSnp],
        txs: &[IndexTranscript],
        hash_index: DenseHashIndex,
        total_seeds: usize,
        chrom_blocks: Option<&[RefAltCacheBlock]>,
    ) -> Result<Self, IndexLimitError> {
        let planes = chrom_blocks.map(|b| {
            let mut off = 0;
            contigs
                .iter()
                .map(|c| {
                    let n = c.seq.len().div_ceil(128);
                    off += n;
                    b.get(off - n..off)
                        .map_or_else(ChromPlanes::default, ChromPlanes::from_blocks)
                })
                .collect()
        });
        Self::try_from_prebuilt_owned(
            contigs.to_vec(),
            (snps, txs),
            (hash_index, total_seeds),
            planes,
        )
    }

    /// Construct a [`VariantSplicedIndex`] consuming owned [`IndexContig`]s and a prebuilt [`DenseHashIndex`],
    /// with optional per-contig prebuilt [`ChromPlanes`] (a contig whose block count mismatches is re-encoded).
    pub fn try_from_prebuilt_owned(
        contigs: Vec<IndexContig>,
        (snps, transcripts): (&[IndexSnp], &[IndexTranscript]),
        (hash_index, total_seeds): (DenseHashIndex, usize),
        chrom_blocks: Option<Vec<ChromPlanes>>,
    ) -> Result<Self, IndexLimitError> {
        let plan = chrom_blocks.map_or(BlockPlan::Encode, BlockPlan::Prebuilt);
        Self::try_from_prebuilt_inner(
            contigs,
            (snps, transcripts),
            (hash_index, total_seeds),
            plan,
        )
    }

    /// Construct a long-read [`VariantSplicedIndex`] from a prebuilt [`DenseHashIndex`], skipping
    /// short-read 2-bit reference planes (`~775 MiB` on `GRCh38`).
    pub fn try_from_prebuilt_owned_long(
        contigs: Vec<IndexContig>,
        (snps, transcripts): (&[IndexSnp], &[IndexTranscript]),
        (hash_index, total_seeds): (DenseHashIndex, usize),
    ) -> Result<Self, IndexLimitError> {
        Self::try_from_prebuilt_inner(
            contigs,
            (snps, transcripts),
            (hash_index, total_seeds),
            BlockPlan::Skip,
        )
    }

    fn try_from_prebuilt_inner(
        contigs: Vec<IndexContig>,
        (snps, transcripts): (&[IndexSnp], &[IndexTranscript]),
        (hash_index, total_seeds): (DenseHashIndex, usize),
        plan: BlockPlan,
    ) -> Result<Self, IndexLimitError> {
        validate_dense_hash_index(&hash_index.as_view())?;
        let mut chroms = try_build_indexed_chroms(contigs, snps, plan)?;
        populate_annotated_junction_tables(&mut chroms, transcripts);
        let virtual_windows = build_virtual_transcript_windows(&chroms, transcripts)?;
        Ok(Self {
            chroms,
            virtual_windows,
            hash_index,
            total_seeds,
            long_seeds: None,
        })
    }

    /// Build a [`VariantSplicedIndex`] from reference contigs, VCF SNPs, and GTF transcripts.
    #[must_use]
    #[expect(clippy::expect_used, reason = "infallible convenience wrapper")]
    pub fn build(contigs: &[IndexContig], snps: &[IndexSnp], txs: &[IndexTranscript]) -> Self {
        Self::try_build(contigs, snps, txs).expect("VariantSplicedIndex::build limit exceeded")
    }

    /// Return `true` when the index represents a full mammalian genome (`> 50M` syncmer seeds).
    #[inline]
    #[must_use]
    pub const fn is_whole_genome(&self) -> bool {
        self.total_seeds > 50_000_000
    }

    /// Release seed and virtual-window search tables no longer needed after long-read alignment
    /// and fusion calling (~4.5-5.3 GiB on `GRCh38`), preserving `chroms` (`ref_seq`, names,
    /// annotations) and `total_seeds` (used by [`Self::is_whole_genome`] during phasing).
    /// Alignment/seed lookups and bitplane readers must not be called on this index afterward.
    pub fn release_search_tables(&mut self) {
        self.hash_index = DenseHashIndex {
            offsets: Vec::new(),
            records: Vec::new(),
        };
        self.virtual_windows = Vec::new();
        self.long_seeds = None;
        for chr in &mut self.chroms {
            chr.blocks = ChromPlanes::default();
        }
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
}

/// Validate that all primary and overflow `CHAIN_BLOOM32` indices in `view` are in-bounds and strictly acyclic.
pub fn validate_hash_index_view_chains(
    view: &PulsarHashIndexView<'_>,
) -> Result<(), IndexLimitError> {
    let ov_len = view.overflow.len();
    let bad_pri = view.primary.iter().find_map(|b| {
        b.records[7]
            .as_chain_bloom()
            .map(|(_, i)| i)
            .filter(|&i| i >= ov_len)
    });
    let bad_ov = view.overflow.iter().enumerate().find_map(|(i, ov)| {
        ov.records[7]
            .as_chain_bloom()
            .map(|(_, n)| n)
            .filter(|&n| n <= i || n >= ov_len)
    });
    if let Some(idx) = bad_pri.or(bad_ov) {
        return Err(IndexLimitError::OverflowChainExhausted {
            index: u32::try_from(idx).unwrap_or(u32::MAX),
            max: u32::try_from(ov_len).unwrap_or(u32::MAX),
        });
    }
    Ok(())
}

#[inline]
pub(crate) const fn pack_virtual_coord(win_id: u32, tpl_pos: u16) -> Option<u32> {
    if win_id >= MAX_VIRTUAL_WINDOWS || tpl_pos >= 512 {
        return None;
    }
    Some(VIRTUAL_COORD_BASE + ((win_id << 9) | (tpl_pos as u32)))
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

type ChromAltPlan = (Vec<(u32, u8)>, Vec<u32>, Vec<u32>, Vec<(u32, u8)>);

fn build_chrom_alt(ref_seq: &[u8], list: Option<&Vec<(u32, u8)>>) -> ChromAltPlan {
    let Some(list) = list else {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    };
    let mut primary: FxHashMap<u32, u8> = FxHashMap::default();
    let (mut het, mut hom, mut alt2) = (Vec::new(), Vec::new(), Vec::new());
    for &(pos, alt_b) in list {
        let p = pos as usize;
        let is_hom = (alt_b & HOM_ALT_FLAG) != 0;
        let clean_alt = (alt_b & 0x7F) | 0x40;
        if p < ref_seq.len()
            && is_acgt(ref_seq[p])
            && is_acgt(clean_alt)
            && !clean_alt.eq_ignore_ascii_case(&ref_seq[p])
        {
            match primary.get(&pos).copied() {
                None => {
                    primary.insert(pos, clean_alt);
                    if is_hom { hom.push(pos) } else { het.push(pos) }
                }
                Some(prev) if !clean_alt.eq_ignore_ascii_case(&prev) => alt2.push((pos, clean_alt)),
                Some(_) => {}
            }
        }
    }
    let mut alt_bases: Vec<(u32, u8)> = primary.into_iter().collect();
    alt_bases.sort_unstable_by_key(|&(p, _)| p);
    het.sort_unstable();
    het.dedup();
    hom.sort_unstable();
    hom.dedup();
    // A third ALT cannot be stored; the first of each site is kept, as the planes hold only one.
    alt2.sort_by_key(|&(p, _)| p);
    alt2.dedup_by_key(|&mut (p, _)| p);
    (alt_bases, het, hom, alt2)
}

enum BlockPlan {
    Encode,
    Prebuilt(Vec<ChromPlanes>),
    Skip,
}

fn build_chrom_blocks(
    skip: bool,
    pre: Option<ChromPlanes>,
    ref_seq: &[u8],
    alt_bases: &[(u32, u8)],
    alt2: &[(u32, u8)],
) -> ChromPlanes {
    if skip {
        return ChromPlanes::default();
    }
    let n_blk = ref_seq.len().div_ceil(128);
    let mut blocks = pre.filter(|p| p.len() == n_blk).unwrap_or_else(|| {
        if alt_bases.is_empty() && alt2.is_empty() {
            ChromPlanes::encode_ref_only(ref_seq)
        } else {
            ChromPlanes::encode_dual_from_ref(ref_seq)
        }
    });
    for &(p, ab) in alt_bases {
        blocks.set_alt_base(p as usize, ab);
    }
    for &(pos, b2) in alt2 {
        blocks.set_ref_base(pos as usize, b2);
    }
    blocks
}

fn try_build_indexed_chroms(
    contigs: Vec<IndexContig>,
    snps: &[IndexSnp],
    plan: BlockPlan,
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
    let (mut offsets, mut flat_offset) = (Vec::with_capacity(contigs.len()), 0u32);
    for c in &contigs {
        offsets.push(flat_offset);
        flat_offset += u32::try_from(c.seq.len()).unwrap_or(VIRTUAL_COORD_BASE);
    }
    let skip_blocks = matches!(plan, BlockPlan::Skip);
    let mut pre: Vec<Option<ChromPlanes>> = match plan {
        BlockPlan::Prebuilt(v) => v.into_iter().map(Some).collect(),
        BlockPlan::Encode | BlockPlan::Skip => Vec::new(),
    };
    pre.resize(contigs.len(), None);
    Ok(contigs
        .into_par_iter()
        .zip(offsets)
        .zip(pre)
        .enumerate()
        .with_max_len(1) // one task per contig, not one per run of large chromosomes
        .map(|(idx, ((c, flat_offset), pre))| {
            let chrom_id = u8::try_from(idx).unwrap_or(0);
            let (alt_bases, het_snps, hom_alt_snps, alt2) =
                build_chrom_alt(&c.seq, snp_map.get(&chrom_id));
            let blocks = build_chrom_blocks(skip_blocks, pre, &c.seq, &alt_bases, &alt2);
            let n_runs = build_n_runs(&c.seq);
            IndexedChrom {
                name: c.name,
                flat_offset,
                ref_seq: c.seq,
                alt_bases,
                blocks,
                alt2_bases: alt2,
                annotated_donors: Vec::new(),
                annotated_acceptors: Vec::new(),
                learned_donors: Vec::new(),
                learned_acceptors: Vec::new(),
                het_snps,
                hom_alt_snps,
                unphased_het_snps: Vec::new(),
                het_phase_sets: Vec::new(),
                het_second_alts: Vec::new(),
                ungenotyped_snps: Vec::new(),
                n_runs,
                sq_curie: None,
            }
        })
        .collect())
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
        chr.annotated_donors.dedup();
        chr.annotated_acceptors
            .sort_unstable_by_key(|&(a, d, s)| (a, d, s as u8));
        chr.annotated_acceptors.dedup();
    }
}

type RawSeed = (u64, u8, u32, bool);

#[derive(Copy, Clone)]
enum SeedBatch {
    Genomic { cid: usize, bi: usize },
    Vwin(usize),
}

fn map_seed_batches<T: Send>(
    chroms: &[IndexedChrom],
    windows: &[VirtualTranscriptWindow],
    exons_by_chr: &[Vec<(u32, u32)>],
    f: impl Fn(&[RawSeed]) -> T + Sync,
) -> Vec<T> {
    let mut batches = Vec::new();
    for (cid, chr) in chroms
        .iter()
        .enumerate()
        .filter(|(_, c)| c.ref_seq.len() >= SYNCMER_K)
    {
        let n_slabs = (chr.ref_seq.len() - SYNCMER_K + 1).div_ceil(GENOMIC_SLAB_STRIDE);
        batches.extend((0..n_slabs.div_ceil(64)).map(|bi| SeedBatch::Genomic { cid, bi }));
    }
    batches.extend((0..windows.len().div_ceil(4_096)).map(SeedBatch::Vwin));
    batches
        .par_iter()
        .with_max_len(1)
        .map(|&batch| match batch {
            SeedBatch::Genomic { cid, bi } => {
                let chr = &chroms[cid];
                let exons = exons_by_chr.get(cid).map(Vec::as_slice);
                let max_s = chr.ref_seq.len() - SYNCMER_K + 1;
                let n_slabs = max_s.div_ceil(GENOMIC_SLAB_STRIDE);
                let (s0, s1) = (bi * 64, ((bi + 1) * 64).min(n_slabs));
                let mut raw = Vec::with_capacity((s1 - s0) * (GENOMIC_SLAB_STRIDE >> 2));
                for si in s0..s1 {
                    extract_slab_seeds_into(chr, si * GENOMIC_SLAB_STRIDE, max_s, exons, &mut raw);
                }
                f(&raw)
            }
            SeedBatch::Vwin(ci) => {
                let start = ci * 4_096;
                let ch = &windows[start..(start + 4_096).min(windows.len())];
                let (mut raw, mut sync_buf) = (Vec::with_capacity(ch.len() * 6), Vec::new());
                for (off, win) in ch.iter().enumerate() {
                    if let Ok(win_id) = u32::try_from(start + off) {
                        collect_single_window_seeds(win, win_id, &mut sync_buf, &mut raw);
                    }
                }
                f(&raw)
            }
        })
        .collect()
}

fn extract_slab_seeds_into(
    chr: &IndexedChrom,
    start: usize,
    max_s: usize,
    exons: Option<&[(u32, u32)]>,
    out: &mut Vec<RawSeed>,
) {
    let emit_limit = GENOMIC_SLAB_STRIDE.min(max_s - start);
    let end = (start + emit_limit + SYNCMER_K - 1).min(chr.ref_seq.len());
    let ref_s = &chr.ref_seq[start..end];
    let flat_b = chr.flat_offset + u32::try_from(start).unwrap_or(0);
    let n0 = out.len();
    scan_ascii_syncmers_into(ref_s, emit_limit, flat_b, VIRTUAL_COORD_BASE, out);
    if chr.alt_window_has_diff(start, end) {
        let mut alt_s = ref_s.to_vec();
        chr.patch_alt_slice(start, &mut alt_s);
        scan_alt_diff_windows(ref_s, &alt_s, emit_limit, flat_b, out);
    }
    if let Some(ex) = exons {
        thin_non_exonic_seeds(out, n0, chr.flat_offset, ex);
    }
}

fn scan_alt_diff_windows(
    ref_slice: &[u8],
    alt_slice: &[u8],
    emit_limit: usize,
    flat_base: u32,
    out: &mut Vec<RawSeed>,
) {
    let n = ref_slice.len();
    let mut alt_raw = Vec::new();
    let mut i = 0usize;
    while i < n {
        if alt_slice[i] == ref_slice[i] {
            i += 1;
            continue;
        }
        let w0 = i.saturating_sub(SYNCMER_K - 1);
        let mut w1 = (i + SYNCMER_K).min(n);
        i += 1;
        while i < (w1 + SYNCMER_K - 1).min(n) {
            if alt_slice[i] != ref_slice[i] {
                w1 = (i + SYNCMER_K).min(n);
            }
            i += 1;
        }
        if w0 < emit_limit {
            alt_raw.clear();
            let w_base = flat_base.saturating_add(u32::try_from(w0).unwrap_or(0));
            scan_ascii_syncmers_into(
                &alt_slice[w0..w1],
                emit_limit - w0,
                w_base,
                VIRTUAL_COORD_BASE,
                &mut alt_raw,
            );
            for &item in &alt_raw {
                let rel = (item.2 - flat_base) as usize;
                if rel + SYNCMER_K <= n
                    && alt_slice[rel..rel + SYNCMER_K] != ref_slice[rel..rel + SYNCMER_K]
                {
                    out.push(item);
                }
            }
        }
    }
}

fn build_virtual_transcript_windows(
    chroms: &[IndexedChrom],
    transcripts: &[IndexTranscript],
) -> Result<Vec<VirtualTranscriptWindow>, IndexLimitError> {
    if chroms.is_empty() || transcripts.is_empty() {
        return Ok(Vec::new());
    }
    let mut by_chr: Vec<Vec<&IndexTranscript>> = vec![Vec::new(); chroms.len()];
    for tx in transcripts {
        if tx.exons.len() >= 2
            && let Some(bucket) = by_chr.get_mut(usize::from(tx.chrom_id))
        {
            bucket.push(tx);
        }
    }
    let windows: Vec<VirtualTranscriptWindow> = chroms
        .par_iter()
        .zip(by_chr.par_iter())
        .with_max_len(1)
        .map(|(chr, txs)| {
            let (mut local, mut seg_buf) = (Vec::new(), Vec::new());
            let mut seen: [FxHashSet<Vec<TemplateExonSeg>>; 4] = Default::default();
            for &tx in txs {
                append_tx_spliced_windows(chr, tx, &mut seen, &mut seg_buf, &mut local);
            }
            local
        })
        .collect::<Vec<_>>()
        .into_iter()
        .flatten()
        .collect();
    check_window_count(windows.len())?;
    Ok(windows)
}

/// Every window needs its own seed coordinates ([`pack_virtual_coord`]); past the cap the last
/// contigs would lose their annotated junctions silently.
pub(crate) const fn check_window_count(count: usize) -> Result<(), IndexLimitError> {
    let max = MAX_VIRTUAL_WINDOWS as usize;
    if count > max {
        return Err(IndexLimitError::TooManyJunctionWindows { count, max });
    }
    Ok(())
}

fn append_tx_spliced_windows(
    chr: &IndexedChrom,
    tx: &IndexTranscript,
    seen: &mut [FxHashSet<Vec<TemplateExonSeg>>; 4],
    seg_buf: &mut Vec<TemplateExonSeg>,
    out: &mut Vec<VirtualTranscriptWindow>,
) {
    if tx.exons.len() < 2 || tx.exons.windows(2).any(|w| w[0].1 >= w[1].0) {
        return;
    }
    let chr_len = chr.ref_seq.len();
    let mut raw: Vec<(usize, usize)> = tx
        .exons
        .iter()
        .filter_map(|&(s, e)| {
            ((e as usize).min(chr_len) > s as usize)
                .then_some((s as usize, (e as usize).min(chr_len)))
        })
        .collect();
    if raw.len() < 2 {
        return;
    }
    raw[0].0 = raw[0].0.min(raw[0].1.saturating_sub(VWIN_HALF));
    if let Some(last) = raw.last_mut() {
        last.1 = last.1.max((last.0 + VWIN_HALF).min(chr_len));
    }
    let (mut segs, mut mrna_len) = (Vec::with_capacity(raw.len()), 0usize);
    for (su, eu) in raw {
        segs.push((mrna_len, u32::try_from(su).unwrap_or(0), eu - su));
        mrna_len += eu - su;
    }
    if mrna_len < SYNCMER_K {
        return;
    }
    let strand_set = &mut seen[tx.strand as usize];
    for &(j_off, _, _) in &segs[1..] {
        let w_start = j_off.saturating_sub(VWIN_HALF);
        let w_end = (j_off + VWIN_HALF).min(mrna_len);
        slice_window_segments_into(&segs, w_start, w_end, seg_buf);
        if seg_buf.len() >= 2 && !strand_set.contains(seg_buf.as_slice()) {
            let win_segs = seg_buf.clone();
            strand_set.insert(win_segs.clone());
            out.push(VirtualTranscriptWindow {
                chrom_id: tx.chrom_id,
                strand: tx.strand,
                template: build_segments_template(chr, &win_segs),
                segments: win_segs,
            });
        }
    }
}

/// True when a seed exceeds `max_occ` total hits and at least 8 of the probed hits are linear genomic loci.
#[inline]
#[must_use]
pub fn is_excessive_genomic_repeat(hits: &[PulsarHashRecord], max_occ: usize) -> bool {
    hits.len() > max_occ
        && hits
            .iter()
            .filter(|r| r.flat_coord() < VIRTUAL_COORD_BASE)
            .count()
            >= 8
}

#[inline]
pub(crate) const fn is_acgt(b: u8) -> bool {
    matches!(b | 0x20, b'a' | b'c' | b'g' | b't' | b'u')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn try_from_prebuilt_owned_patches_alt_bases_onto_ref_only_blocks() {
        let mut seq: Vec<u8> = (0..512usize).map(|i| b"ACGT"[(i * 7 + 1) & 3]).collect();
        seq[100] = b'A';
        seq[300] = b'C';
        let ctg = IndexContig {
            name: "chr1".into(),
            seq: seq.clone(),
        };
        let snps = [
            IndexSnp {
                chrom_id: 0,
                pos_0b: 100,
                alt_base: b'G',
            },
            IndexSnp {
                chrom_id: 0,
                pos_0b: 300,
                alt_base: b'T',
            },
        ];
        let full = VariantSplicedIndex::build(std::slice::from_ref(&ctg), &snps, &[]);
        let ref_only = ChromPlanes::encode(&seq, &seq);
        assert!(matches!(ref_only, ChromPlanes::RefOnly(_)));
        let rebuilt = VariantSplicedIndex::try_from_prebuilt_owned(
            vec![ctg],
            (&snps, &[]),
            (full.hash_index.clone(), full.total_seeds),
            Some(vec![ref_only]),
        )
        .expect("prebuilt with RefOnly blocks + SNPs");
        assert!(matches!(rebuilt.chroms[0].blocks, ChromPlanes::Dual(_)));
        assert_eq!(rebuilt.chroms[0].blocks, full.chroms[0].blocks);
        for pos in [100usize, 300] {
            assert_eq!(
                rebuilt.chroms[0].blocks.extract_u64_planes(pos),
                full.chroms[0].blocks.extract_u64_planes(pos)
            );
        }
    }
}
