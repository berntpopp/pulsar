//! Smoke tests `H3` (`AVX-512` abridged realignment cascade) and `H4` (inline `FRASER` 2.0 / `Outrigger`).

use std::path::Path;
use std::time::Instant;

use pulsar_core::realign::{RealignTier, SplicedLocusTemplate};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, FragmentObservation, HaplotypeTag,
    PackedJunctionKey, ReducedSpliceTensor, SpliceStrand, SpliceTensorConfig, SpliceTensorShard,
    compute_fraser2_jaccard, extract_outrigger_se_mxe, reduce_splice_shards,
};
use pulsar_io::bam_min::read_bam_fragments;
use rand::{Rng, RngCore, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::kernels::realign_cascade::{
    BucketReadQuery, verify_bucket_cascade, verify_read_banded_edit_oracle,
};
use crate::smoke::{H3RealignReport, H4SplicingReport, SmokeScale, throughput_mitems};

fn build_smoke_template() -> (SplicedLocusTemplate, [u8; 320]) {
    let mut alt = *b"ACGTACGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCT\
                    CGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTA\
                    GCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCG\
                    TAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGAT\
                    CGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTA";
    let r_ref = alt;
    for &p in &[22usize, 58, 105, 148, 192, 230, 275] {
        alt[p] = match r_ref[p] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }
    (SplicedLocusTemplate::from_ref_alt_ascii(&r_ref, &alt), alt)
}

fn gen_smoke_reads(tpl_alt: &[u8; 320], num_reads: usize, seed: u64) -> Vec<BucketReadQuery> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let qual = [b'I'; 150];
    (0..num_reads)
        .map(|i| {
            #[expect(clippy::cast_possible_truncation, reason = "stagger <= 50 fits in u16")]
            let delta = (i % 50) as u16;
            let off = usize::from(delta);
            let mut r = tpl_alt[off..off + 150].to_vec();
            match rng.gen_range(0..100) {
                0..30 => r[17] = if r[17] == b'A' { b'C' } else { b'A' },
                85..95 => {
                    r.remove(60);
                    r.push(tpl_alt[off + 150]);
                }
                95..100 => {
                    r.insert(60, b'C');
                    r.pop();
                }
                _ => {}
            }
            BucketReadQuery {
                read: PackedRead2Bit::from_ascii(&r, &qual),
                stagger_offset: delta,
            }
        })
        .collect()
}

/// Run Smoke Test 3: `AVX-512` abridged realignment cascade (`H3`).
#[must_use]
pub fn run_h3_avx512_abridged_realign(scale: SmokeScale) -> H3RealignReport {
    let (num_reads, dp_subset, oracle_checked) = match scale {
        SmokeScale::Quick => (4_096usize, 512usize, 512usize),
        SmokeScale::Full => (200_000usize, 20_000usize, 2_048usize),
    };
    let (tpl, tpl_alt) = build_smoke_template();
    let queries = gen_smoke_reads(&tpl_alt, num_reads, 0x5055_4C53_4152_0003);

    let t0 = Instant::now();
    let cascade_res = verify_bucket_cascade(&tpl, &queries, 2, 10);
    let cas_dur = t0.elapsed();
    let cas_rate = throughput_mitems(num_reads, cas_dur);
    #[expect(clippy::cast_precision_loss, reason = "dur and count fit in f64")]
    let cas_ns = (cas_dur.as_nanos() as f64) / (num_reads as f64);

    let dp_queries = &queries[..dp_subset.min(queries.len())];
    let t0 = Instant::now();
    for q in dp_queries {
        let _ = verify_read_banded_edit_oracle(&tpl, q, 10);
    }
    let dp_dur = t0.elapsed();
    let dp_rate = throughput_mitems(dp_queries.len(), dp_dur);
    #[expect(clippy::cast_precision_loss, reason = "dur and count fit in f64")]
    let dp_ns = (dp_dur.as_nanos() as f64) / (dp_queries.len() as f64);

    let check_n = oracle_checked.min(queries.len());
    let oracle_exact_matches = queries[..check_n]
        .iter()
        .zip(&cascade_res[..check_n])
        .filter(|(q, r)| r.edit_distance == verify_read_banded_edit_oracle(&tpl, q, 10))
        .count();

    let tier0_hits = cascade_res
        .iter()
        .filter(|r| r.tier == RealignTier::Tier0HammingVcf)
        .count();
    #[expect(clippy::cast_precision_loss, reason = "read count fits in f64")]
    let tier0_fraction = (tier0_hits as f64) / (num_reads as f64);
    let speedup = if cas_ns > 0.0 { dp_ns / cas_ns } else { 0.0 };

    H3RealignReport {
        num_reads,
        cascade_mreads_per_sec: cas_rate,
        cascade_ns_per_read: cas_ns,
        scalar_dp_mreads_per_sec: dp_rate,
        scalar_dp_ns_per_read: dp_ns,
        speedup_vs_scalar_dp: speedup,
        tier0_fraction,
        oracle_exact_matches,
        oracle_checked: check_n,
    }
}

#[derive(Clone, Copy)]
struct CompactSimFrag {
    chrom_id: u8,
    is_spliced: bool,
    donor: u32,
    acc: u32,
}

fn gen_synthetic_fragments(n: usize, seed: u64) -> Vec<CompactSimFrag> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let denom = n.max(1);
    (0..n)
        .map(|i| {
            let r = rng.next_u32();
            // Pillar I pre-buckets fragments by locus before Pillar V streaming accumulation.
            #[expect(clippy::integer_division, reason = "deterministic locus block index")]
            let gene_idx = (i * 1024) / denom;
            let gene = u32::try_from(gene_idx).unwrap_or(0) & 1023;
            let chrom_id = u8::try_from(gene >> 7).unwrap_or(0);
            let b = (gene & 127) * 32_768 + 1_000;
            let (is_spliced, donor, acc) = match (r >> 10) & 7 {
                0..=2 => (true, b + 150, b + 1_500),
                3 => (true, b + 1_650, b + 4_500),
                4 => (true, b + 150, b + 4_500),
                5 => (true, b + 150, b + 3_000),
                6 => (true, b + 3_150, b + 4_500),
                _ => (false, b + 100, b + 250),
            };
            CompactSimFrag {
                chrom_id,
                is_spliced,
                donor,
                acc,
            }
        })
        .collect()
}

fn observe_compact_chunk(chunk: &[CompactSimFrag]) -> SpliceTensorShard {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig { min_anchor: 5 });
    let mut obs = FragmentObservation {
        chrom_id: 0,
        haplotype: HaplotypeTag::Unknown,
        spans: Vec::with_capacity(2),
        junctions: Vec::with_capacity(1),
    };
    for cf in chunk {
        obs.chrom_id = cf.chrom_id;
        obs.spans.clear();
        obs.junctions.clear();
        if cf.is_spliced {
            obs.spans
                .push(AlignedSpan::new(cf.donor - 75, cf.donor, 75));
            obs.spans.push(AlignedSpan::new(cf.acc, cf.acc + 75, 75));
            obs.junctions.push(CandidateJunction::new(
                cf.donor,
                cf.acc,
                75,
                75,
                SpliceStrand::Forward,
            ));
        } else {
            obs.spans.push(AlignedSpan::new(cf.donor, cf.acc, 150));
        }
        shard.observe_fragment(&obs);
    }
    shard
}

fn frag_eroded_intervals(frag: &FragmentObservation, min_anchor: u16) -> Vec<(u32, u32)> {
    let m = u32::from(min_anchor);
    let mut v: Vec<(u32, u32)> = frag
        .spans
        .iter()
        .filter(|s| {
            s.end > s.start && (s.end - s.start) >= (m << 1) && s.matched_bases >= (min_anchor << 1)
        })
        .map(|s| (s.start + m, s.end + 1 - m))
        .filter(|&(l, h)| l < h)
        .collect();
    if v.is_empty() {
        return v;
    }
    v.sort_unstable_by_key(|&(l, _)| l);
    let mut merged = Vec::with_capacity(v.len());
    let (mut cur_l, mut cur_h) = v[0];
    for &(l, h) in &v[1..] {
        if l <= cur_h {
            cur_h = cur_h.max(h);
        } else {
            merged.push((cur_l, cur_h));
            cur_l = l;
            cur_h = h;
        }
    }
    merged.push((cur_l, cur_h));
    merged
}

/// Compare the tensor's split counts with a naive recount of the same fragments. This checks the streaming
/// accumulation, not `FRASER`: both sides come from pulsar's own BAM reader.
fn check_bam_split_parity(tensor: &ReducedSpliceTensor, frags: &[FragmentObservation]) -> bool {
    let mut bf = FxHashMap::default();
    for f in frags {
        let mut seen = [PackedJunctionKey(0); 16];
        let mut n = 0;
        for c in &f.junctions {
            if c.left_anchor >= 5
                && c.right_anchor >= 5
                && let Some(k) =
                    PackedJunctionKey::new(f.chrom_id, c.donor_pos, c.acceptor_pos, c.strand)
                && !seen[..n].contains(&k)
            {
                *bf.entry(k).or_insert(0) += 1;
                if n < 16 {
                    seen[n] = k;
                    n += 1;
                }
            }
        }
    }
    bf.len() == tensor.junctions.len()
        && bf
            .iter()
            .all(|(k, v)| tensor.junctions.get(k).is_some_and(|a| a.split == *v))
}

fn check_bam_unsplit_parity(tensor: &ReducedSpliceTensor, frags: &[FragmentObservation]) -> bool {
    let eroded: Vec<(u8, Vec<(u32, u32)>)> = frags
        .iter()
        .map(|f| (f.chrom_id, frag_eroded_intervals(f, 5)))
        .collect();
    tensor.junctions.keys().all(|k| {
        [k.donor_pos(), k.acceptor_pos()].iter().all(|&pos| {
            let bf: u32 = eroded
                .iter()
                .filter(|(c, _)| *c == k.chrom_id())
                .map(|(_, ivs)| u32::from(ivs.iter().any(|&(lo, hi)| lo <= pos && pos < hi)))
                .sum();
            bf == tensor.unsplit_at(k.chrom_id(), pos)
        })
    })
}

fn verify_fraser_bams(repo_root: &Path) -> (usize, usize, bool, bool) {
    let fraser_dir = repo_root.join("data/raw/fraser");
    let (mut bams, mut frags, mut s_ok, mut u_ok) = (0, 0, true, true);
    for name in &["sample1.bam", "sample2.bam", "sample3.bam"] {
        let path = fraser_dir.join(name);
        if let Ok(s) = read_bam_fragments(&path, 2) {
            bams += 1;
            frags += s.fragments.len();
            let mut sh = SpliceTensorShard::new(SpliceTensorConfig { min_anchor: 5 });
            for f in &s.fragments {
                sh.observe_fragment(f);
            }
            let t = reduce_splice_shards([sh]);
            s_ok &= check_bam_split_parity(&t, &s.fragments);
            u_ok &= check_bam_unsplit_parity(&t, &s.fragments);
        }
    }
    let checked = bams > 0; // nothing compared is not parity
    (bams, frags, checked && s_ok, checked && u_ok)
}

/// Run Smoke Test 4: inline `FRASER` Jaccard and `Outrigger` tensor engine (`H4`).
#[must_use]
pub fn run_h4_inline_fraser_jaccard(scale: SmokeScale, repo_root: &Path) -> H4SplicingReport {
    let synth_count = match scale {
        SmokeScale::Quick => 8_192usize,
        SmokeScale::Full => 4_000_000usize,
    };
    let synth_frags = gen_synthetic_fragments(synth_count, 0x5055_4C53_4152_0003);

    let t0 = Instant::now();
    let threads = rayon::current_num_threads().max(1);
    let chunk_len = synth_frags.len().div_ceil(threads).max(128);
    let shards: Vec<SpliceTensorShard> = synth_frags
        .par_chunks(chunk_len)
        .map(observe_compact_chunk)
        .collect();
    let reduced = reduce_splice_shards(shards);
    let _jaccard = compute_fraser2_jaccard(&reduced, DEFAULT_JACCARD_PSEUDOCOUNT);
    let outrigger = extract_outrigger_se_mxe(&reduced, 5_000);
    let elapsed = t0.elapsed();
    let inline_rate = throughput_mitems(synth_count, elapsed);

    let (bams_verified, bam_frags, split_ok, unsplit_ok) = verify_fraser_bams(repo_root);

    H4SplicingReport {
        synthetic_fragments: synth_count,
        inline_mfrags_per_sec: inline_rate,
        fraser_bams_verified: bams_verified,
        fraser_bam_fragments: bam_frags,
        oracle_split_exact_parity: split_ok,
        oracle_unsplit_exact_parity: unsplit_ok,
        outrigger_se_count: outrigger.skipped_exons.len(),
        outrigger_mxe_count: outrigger.mutually_exclusive_exons.len(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parity_checks_accept_the_tensor_and_reject_a_tampered_one() {
        let span = |s: u32, e: u32| AlignedSpan::new(s, e, 75);
        let mut frags: Vec<FragmentObservation> = (0..40u32)
            .map(|i| FragmentObservation {
                chrom_id: 0,
                haplotype: HaplotypeTag::Unknown,
                spans: vec![span(925, 1_000), span(2_000, 2_075)],
                junctions: vec![CandidateJunction::new(
                    1_000,
                    2_000 + (i % 2) * 300,
                    75,
                    75,
                    SpliceStrand::Forward,
                )],
            })
            .collect();
        frags.push(FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::Unknown,
            spans: vec![span(960, 1_060)],
            junctions: Vec::new(),
        });
        let count = |fs: &[FragmentObservation]| {
            let mut sh = SpliceTensorShard::new(SpliceTensorConfig { min_anchor: 5 });
            for f in fs {
                sh.observe_fragment(f);
            }
            reduce_splice_shards([sh])
        };
        let tensor = count(&frags);
        assert_eq!(tensor.junctions.len(), 2);
        assert!(check_bam_split_parity(&tensor, &frags));
        assert!(check_bam_unsplit_parity(&tensor, &frags));
        assert!(!check_bam_split_parity(&count(&frags[1..]), &frags));
        assert!(!check_bam_unsplit_parity(&count(&frags[..40]), &frags));
    }

    #[test]
    fn missing_fraser_bams_are_not_reported_as_parity() {
        let none = std::env::temp_dir().join("pulsar_h4_no_such_repo");
        assert_eq!(verify_fraser_bams(&none), (0, 0, false, false));
    }
}
