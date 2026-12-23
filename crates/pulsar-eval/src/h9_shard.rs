//! Distributed multi-node sharding, atomic per-sample checkpointing, and on-demand
//! full-depth `SRA` (`AWS S3` + `fasterq-dump`) staging for `H9C` (`Geuvadis` / `MAGE` cohort).

use std::fmt::Write as _;
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};
use std::process::Command;

use pulsar_core::aligner::{IndexedChrom, VariantSplicedIndex};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    Fraser2CohortOutlier, Fraser2JaccardRow, PackedJunctionKey, SpliceStrand,
};
use pulsar_io::fastq::read_fastq_pairs_2bit;
use rayon::prelude::*;

use crate::h9_cohort::PeWholeGenomeSample;
use crate::real_data::EvalError;

const MIN_FULL_GEUV_FRAGMENTS: usize = 1_000_000;

/// Parse optional `PULSAR_H9_PE_SHARD="idx/total"` environment variable (`0 <= idx < total`).
///
/// # Errors
/// Returns [`EvalError`] for a malformed value: running the full cohort instead would be a surprise.
pub fn parse_pe_shard_env() -> Result<Option<(usize, usize)>, EvalError> {
    shard_from_env_value(std::env::var("PULSAR_H9_PE_SHARD").ok().as_deref())
}

fn shard_from_env_value(raw: Option<&str>) -> Result<Option<(usize, usize)>, EvalError> {
    let Some(raw) = raw.filter(|r| !r.trim().is_empty()) else {
        return Ok(None);
    };
    parse_shard_spec(raw).map(Some).ok_or_else(|| {
        EvalError::MissingData(format!(
            "PULSAR_H9_PE_SHARD=`{raw}` is not `<idx>/<total>` with idx < total"
        ))
    })
}

/// Parse a `"idx/total"` shard specification string (`0 <= idx < total`).
#[must_use]
pub fn parse_shard_spec(raw: &str) -> Option<(usize, usize)> {
    let (idx_s, tot_s) = raw.trim().split_once('/')?;
    let idx = idx_s.trim().parse::<usize>().ok()?;
    let total = tot_s.trim().parse::<usize>().ok()?;
    (total > 0 && idx < total).then_some((idx, total))
}

/// Return true when `PULSAR_H9_REQUIRE_FULL_GEUV` is enabled (`"1"` or `"true"`).
#[must_use]
pub fn require_full_geuv_env() -> bool {
    std::env::var("PULSAR_H9_REQUIRE_FULL_GEUV")
        .is_ok_and(|v| matches!(v.trim(), "1" | "true" | "TRUE"))
}

/// Return true when `PULSAR_H9_PE_SHARD` or `PULSAR_H9_USE_SHARD_CACHE=1` is active.
#[must_use]
pub fn use_shard_cache_env() -> bool {
    parse_pe_shard_env().is_ok_and(|s| s.is_some())
        || std::env::var("PULSAR_H9_USE_SHARD_CACHE")
            .is_ok_and(|v| matches!(v.trim(), "1" | "true" | "TRUE"))
}

/// Return the effective prefetch batch size (`1` when staging full-depth SRA runs, `default_batch` otherwise).
#[must_use]
pub fn effective_pe_batch_size(default_batch: usize) -> usize {
    if std::env::var("PULSAR_H9_SRA_STAGE_SCRIPT").is_ok_and(|s| !s.trim().is_empty()) {
        1
    } else {
        default_batch
    }
}

/// Filter a sorted `(sample_id, r1, r2)` manifest to the items assigned to `shard`.
#[must_use]
pub fn filter_pe_manifest_for_shard(
    manifest: Vec<(String, PathBuf, PathBuf)>,
    shard: Option<(usize, usize)>,
) -> Vec<(String, PathBuf, PathBuf)> {
    let Some((idx, total)) = shard else {
        return manifest;
    };
    manifest
        .into_iter()
        .enumerate()
        .filter_map(|(i, item)| (i % total == idx).then_some(item))
        .collect()
}

type PeSampleAndRows = (PeWholeGenomeSample, Vec<Fraser2JaccardRow>);
type ManifestItem = (String, PathBuf, PathBuf);

/// Partition `manifest` into already-checkpointed records and uncached manifest entries.
#[must_use]
pub fn partition_cached_pe_manifest(
    (cache_dir, key): (&Path, &str),
    manifest: Vec<ManifestItem>,
    use_cache: bool,
) -> (Vec<PeSampleAndRows>, Vec<ManifestItem>) {
    if !use_cache {
        return (Vec::new(), manifest);
    }
    let req_full = require_full_geuv_env();
    let loaded: Vec<Result<PeSampleAndRows, ManifestItem>> = manifest
        .into_par_iter()
        .map(|item| {
            load_cached_pe_sample((cache_dir, key), &item, req_full).map_or_else(|| Err(item), Ok)
        })
        .collect();
    let (mut cached, mut uncached) = (Vec::new(), Vec::new());
    for res in loaded {
        match res {
            Ok(rec) => cached.push(rec),
            Err(item) => uncached.push(item),
        }
    }
    (cached, uncached)
}

/// Key of a checkpoint: this executable (aligner and its settings) and the content of `index`
/// (FASTA + GTF). The commit of the current directory says nothing about either.
///
/// # Errors
/// Returns [`EvalError`] if the running executable cannot be read.
pub fn shard_cache_key(index: &VariantSplicedIndex) -> Result<String, EvalError> {
    let read = |p: PathBuf| std::fs::read(&p).map_err(|e| (p, e));
    let exe = std::env::current_exe()
        .map_err(|e| (PathBuf::from("current_exe"), e))
        .and_then(read)
        .map_err(|(path, source)| {
            EvalError::Io(pulsar_io::error::IoError::File { path, source })
        })?;
    let mut h = rustc_hash::FxHasher::default();
    exe.hash(&mut h);
    let exe_hash = h.finish();
    let mut h = rustc_hash::FxHasher::default();
    index.total_seeds.hash(&mut h);
    for c in &index.chroms {
        c.name.hash(&mut h);
        c.ref_seq.hash(&mut h);
        for &(donor, acceptor, strand) in &c.annotated_donors {
            (donor, acceptor, strand as u8).hash(&mut h);
        }
    }
    Ok(format!("{exe_hash:016x}-{:016x}", h.finish()))
}

/// Sizes of the FASTQ pair, or `-` when it is gone (checkpoints may outlive their reads).
fn reads_stamp((_, r1, r2): &ManifestItem) -> String {
    match (r1.metadata(), r2.metadata()) {
        (Ok(a), Ok(b)) => format!("{}:{}", a.len(), b.len()),
        _ => "-".to_owned(),
    }
}

fn parse_pe_header_line(line: &str, key: &str, reads: &str) -> Option<PeWholeGenomeSample> {
    let mut p = line.split('\t');
    let sample = PeWholeGenomeSample {
        sample_id: p.next()?.to_owned(),
        total_fragments: p.next()?.parse().ok()?,
        mapped_fragments: p.next()?.parse().ok()?,
        spliced_fragments: p.next()?.parse().ok()?,
        jaccard_junctions: p.next()?.parse().ok()?,
        outrigger_se: p.next()?.parse().ok()?,
        outrigger_mxe: p.next()?.parse().ok()?,
        align_ms: p.next()?.parse().ok()?,
        fragments_per_sec: p.next()?.parse().ok()?,
    };
    let allow_stale = std::env::var("PULSAR_H9_ALLOW_STALE_CACHE")
        .is_ok_and(|v| matches!(v.trim(), "1" | "true" | "TRUE"));
    let fresh = p.next() == Some(key) && p.next().is_some_and(|r| reads == "-" || r == reads);
    (allow_stale || fresh).then_some(sample)
}

fn parse_jaccard_row_line(line: &str) -> Option<Fraser2JaccardRow> {
    let mut p = line.split('\t');
    Some(Fraser2JaccardRow {
        key: PackedJunctionKey(p.next()?.parse().ok()?),
        split_count: p.next()?.parse().ok()?,
        ambiguous_split: 0,
        h1_alt_count: p.next()?.parse().ok()?,
        h2_ref_count: p.next()?.parse().ok()?,
        donor_split_sum: p.next()?.parse().ok()?,
        acceptor_split_sum: p.next()?.parse().ok()?,
        unsplit_donor: p.next()?.parse().ok()?,
        unsplit_acceptor: p.next()?.parse().ok()?,
        jaccard: p.next()?.parse().ok()?,
    })
}

/// Load a previously checkpointed `(PeWholeGenomeSample, Vec<Fraser2JaccardRow>)` from `cache_dir/{sid}.tsv`.
///
/// Returns `None` (align again) unless `key` ([`shard_cache_key`]) and the FASTQ sizes match.
#[must_use]
pub fn load_cached_pe_sample(
    (cache_dir, key): (&Path, &str),
    item: &ManifestItem,
    require_full_geuv: bool,
) -> Option<PeSampleAndRows> {
    let sid = item.0.as_str();
    let txt = std::fs::read_to_string(cache_dir.join(format!("{sid}.tsv"))).ok()?;
    let mut lines = txt.lines();
    let sample = parse_pe_header_line(lines.next()?, key, &reads_stamp(item))?;
    if require_full_geuv
        && (sid.starts_with("GEUV_") || sid.starts_with("MAGE_"))
        && sample.total_fragments < MIN_FULL_GEUV_FRAGMENTS
    {
        return None;
    }
    let mut rows = Vec::with_capacity(sample.jaccard_junctions);
    for l in lines.filter(|l| !l.is_empty()) {
        rows.push(parse_jaccard_row_line(l)?);
    }
    (crate::real_data::split_junctions(&rows) == sample.jaccard_junctions).then_some((sample, rows))
}

fn format_cached_pe_record(
    sample: &PeWholeGenomeSample,
    rows: &[Fraser2JaccardRow],
    (key, reads): (&str, &str),
) -> String {
    let mut out = String::with_capacity(128 + rows.len() * 48);
    let _ = writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{key}\t{reads}",
        sample.sample_id,
        sample.total_fragments,
        sample.mapped_fragments,
        sample.spliced_fragments,
        sample.jaccard_junctions,
        sample.outrigger_se,
        sample.outrigger_mxe,
        sample.align_ms,
        sample.fragments_per_sec,
    );
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.8}",
            r.key.0,
            r.split_count,
            r.h1_alt_count,
            r.h2_ref_count,
            r.donor_split_sum,
            r.acceptor_split_sum,
            r.unsplit_donor,
            r.unsplit_acceptor,
            r.jaccard
        );
    }
    out
}

/// Atomically persist the `done` samples of `batch` as checkpoints with their key and FASTQ sizes.
pub fn save_cached_pe_batch(
    (cache_dir, key): (&Path, &str),
    batch: &[ManifestItem],
    done: &[PeSampleAndRows],
    enabled: bool,
) {
    if !enabled || std::fs::create_dir_all(cache_dir).is_err() {
        return;
    }
    for (sample, rows) in done {
        let Some(item) = batch.iter().find(|i| i.0 == sample.sample_id) else {
            continue;
        };
        let txt = format_cached_pe_record(sample, rows, (key, &reads_stamp(item)));
        let tmp = cache_dir.join(format!(
            "{}.tsv.tmp.{}",
            sample.sample_id,
            std::process::id()
        ));
        let dst = cache_dir.join(format!("{}.tsv", sample.sample_id));
        if pulsar_io::retry_io::write_file(&tmp, txt).is_err()
            || std::fs::rename(&tmp, &dst).is_err()
        {
            let _ = std::fs::remove_file(&tmp);
        }
    }
}

/// Read packed 2-bit paired-end reads for `sid`, optionally staging full-depth FASTQs via `PULSAR_H9_SRA_STAGE_SCRIPT`.
///
/// # Errors
/// Returns [`EvalError`] if the underlying FASTQ pair cannot be read.
pub fn read_or_stage_pe_pairs(
    sid: &str,
    r1: &Path,
    r2: &Path,
    max_pe: Option<usize>,
) -> Result<Vec<(PackedRead2Bit, PackedRead2Bit)>, EvalError> {
    if max_pe.is_none()
        && (sid.starts_with("GEUV_") || sid.starts_with("MAGE_"))
        && let Ok(script) = std::env::var("PULSAR_H9_SRA_STAGE_SCRIPT")
        && !script.trim().is_empty()
        && let Some(pairs) = try_stage_and_read_sra(script.trim(), sid, r1, r2)
    {
        return Ok(pairs);
    }
    read_fastq_pairs_2bit(r1, r2, max_pe).map_err(EvalError::from)
}

fn try_stage_and_read_sra(
    script: &str,
    sid: &str,
    r1: &Path,
    r2: &Path,
) -> Option<Vec<(PackedRead2Bit, PackedRead2Bit)>> {
    let out = Command::new("python3")
        .arg(script)
        .arg(sid)
        .arg(r1)
        .arg(r2)
        .output()
        .ok()?;
    if !out.status.success() {
        return None;
    }
    let stdout = String::from_utf8(out.stdout).ok()?;
    let line = stdout.lines().rev().find(|l| !l.trim().is_empty())?;
    let mut parts = line.trim().split('\t');
    let staged_r1 = PathBuf::from(parts.next()?);
    let staged_r2 = PathBuf::from(parts.next()?);
    let cleanup_dir = parts.next().map(PathBuf::from);
    let res = read_fastq_pairs_2bit(&staged_r1, &staged_r2, None).ok();
    if let Some(dir) = cleanup_dir {
        let _ = std::fs::remove_dir_all(dir);
    } else {
        let _ = std::fs::remove_file(&staged_r1);
        let _ = std::fs::remove_file(&staged_r2);
    }
    res.filter(|v| !v.is_empty())
}

fn classify_junction_and_motif(
    chrom: &IndexedChrom,
    donor: u32,
    acceptor: u32,
    strand: SpliceStrand,
) -> (&'static str, String) {
    let has_exact = chrom
        .annotated_donors
        .binary_search_by_key(&(donor, acceptor), |&(d, a, _)| (d, a))
        .is_ok();
    let has_d = chrom
        .annotated_donors
        .partition_point(|&(d, _, _)| d < donor)
        < chrom.annotated_donors.len()
        && chrom.annotated_donors[chrom
            .annotated_donors
            .partition_point(|&(d, _, _)| d < donor)]
        .0 == donor;
    let has_a = chrom
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < acceptor)
        < chrom.annotated_acceptors.len()
        && chrom.annotated_acceptors[chrom
            .annotated_acceptors
            .partition_point(|&(a, _, _)| a < acceptor)]
        .0 == acceptor;
    let cls = if has_exact {
        "Annotated_Known_Intron"
    } else if has_d && has_a {
        "Novel_Combo_ExonSkip"
    } else if has_d || has_a {
        "Novel_HalfAnchored_Cryptic"
    } else {
        "Novel_Unanchored_Intron"
    };
    let (d_idx, a_idx) = (donor as usize, acceptor as usize);
    let motif = if a_idx >= 2 && a_idx <= chrom.ref_seq.len() && d_idx + 2 <= chrom.ref_seq.len() {
        let d2 = &chrom.ref_seq[d_idx..d_idx + 2];
        let a2 = &chrom.ref_seq[a_idx - 2..a_idx];
        if strand == SpliceStrand::Reverse {
            let rc = |b: u8| match b.to_ascii_uppercase() {
                b'A' => 'T',
                b'T' => 'A',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'N',
            };
            format!("{}{}-{}{}", rc(a2[1]), rc(a2[0]), rc(d2[1]), rc(d2[0]))
        } else {
            format!(
                "{}{}-{}{}",
                char::from(d2[0].to_ascii_uppercase()),
                char::from(d2[1].to_ascii_uppercase()),
                char::from(a2[0].to_ascii_uppercase()),
                char::from(a2[1].to_ascii_uppercase())
            )
        }
    } else {
        "NN-NN".to_owned()
    };
    (cls, motif)
}

/// Persist significant `FRASER 2.0` Beta-Binomial cohort outlier calls to `results/raw/H9_cohort_outliers.tsv`.
///
/// # Errors
/// Returns [`EvalError`] if creating `results/raw` or writing `H9_cohort_outliers.tsv` fails.
pub fn write_h9_outliers_tsv(
    repo_root: &Path,
    index: &VariantSplicedIndex,
    samples: &[PeWholeGenomeSample],
    outliers: &[Fraser2CohortOutlier],
) -> Result<(), EvalError> {
    let raw_dir = repo_root.join("results/raw");
    std::fs::create_dir_all(&raw_dir).map_err(|source| {
        EvalError::Io(pulsar_io::error::IoError::File {
            path: raw_dir.clone(),
            source,
        })
    })?;
    let dst = raw_dir.join("H9_cohort_outliers.tsv");
    let mut out = String::with_capacity(256 + outliers.len() * 128);
    let _ = writeln!(
        out,
        "sample_id\tchrom\tdonor_0b\tacceptor_0b\tintron_len\tstrand\tmotif\tjunction_class\tsplit_count\ttotal_denom\tsample_jaccard\tcohort_mean_jaccard\tdelta_jaccard\tz_score\tp_value\tpadj_fdr"
    );
    for o in outliers {
        let sid = samples
            .get(o.sample_idx)
            .map_or("unknown", |s| s.sample_id.as_str());
        let k = o.row.key;
        let (cid, d, a, st) = (
            k.chrom_id() as usize,
            k.donor_pos(),
            k.acceptor_pos(),
            k.strand(),
        );
        let st_ch = match st {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            _ => '.',
        };
        let (cname, cls, motif) = index.chroms.get(cid).map_or_else(
            || ("unknown", "Unknown", "NN-NN".to_owned()),
            |c| {
                let (cl, mo) = classify_junction_and_motif(c, d, a, st);
                (c.name.as_str(), cl, mo)
            },
        );
        let _ = writeln!(
            out,
            "{sid}\t{cname}\t{d}\t{a}\t{}\t{st_ch}\t{motif}\t{cls}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.4e}\t{:.4e}",
            a.saturating_sub(d),
            o.row.split_count,
            o.total_denom,
            o.row.jaccard,
            o.cohort_mean_jaccard,
            o.delta_jaccard,
            o.z_score,
            o.p_value,
            o.padj_fdr
        );
    }
    pulsar_io::partial_file::write_output(&dst, out)
        .map_err(|source| EvalError::Io(pulsar_io::error::IoError::File { path: dst, source }))
}

/// Split `manifest` into batches of at most `max_b` items and `budget` summed `weight` (>= 1 item each).
pub(crate) fn batch_slices<T>(
    manifest: &[T],
    max_b: usize,
    budget: u64,
    weight: impl Fn(&T) -> u64,
) -> Vec<&[T]> {
    let (mut batches, mut idx) = (Vec::new(), 0usize);
    while idx < manifest.len() {
        let (mut bytes, mut step) = (0u64, 0usize);
        for item in &manifest[idx..(idx + max_b).min(manifest.len())] {
            let w = weight(item);
            if step > 0 && bytes.saturating_add(w) > budget {
                break;
            }
            (bytes, step) = (bytes.saturating_add(w), step + 1);
        }
        let step = step.max(1);
        batches.push(&manifest[idx..idx + step]);
        idx += step;
    }
    batches
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::h9_cohort::evaluate_h9_gate;
    use crate::h9_giab::GiabHg002TruthMetrics;

    #[test]
    fn shard_spec_and_manifest_filtering_are_deterministic() {
        assert_eq!(parse_shard_spec("0/10"), Some((0, 10)));
        assert_eq!(parse_shard_spec("9/10"), Some((9, 10)));
        assert_eq!(parse_shard_spec("10/10"), None);
        assert_eq!(parse_shard_spec("0/0"), None);

        let manifest: Vec<(String, PathBuf, PathBuf)> = (0..10)
            .map(|i| {
                (
                    format!("GEUV_S{i}"),
                    PathBuf::from("a.fq"),
                    PathBuf::from("b.fq"),
                )
            })
            .collect();
        let s0 = filter_pe_manifest_for_shard(manifest, Some((0, 3)));
        let ids: Vec<&str> = s0.iter().map(|(id, _, _)| id.as_str()).collect();
        assert_eq!(ids, vec!["GEUV_S0", "GEUV_S3", "GEUV_S6", "GEUV_S9"]);

        let mut giab = GiabHg002TruthMetrics::default();
        assert!(!evaluate_h9_gate(&giab, (950, 1_000), (950, 1_000)));
        giab.external_oracle_verified = true;
        giab.gate_passed = true;
        assert!(!evaluate_h9_gate(&giab, (1, 1_000), (1, 1_000)));
        assert!(evaluate_h9_gate(&giab, (900, 1_000), (950, 1_000)));
        assert!(!evaluate_h9_gate(&giab, (899, 1_000), (950, 1_000)));
    }

    #[test]
    fn malformed_shard_spec_is_an_error_not_a_full_run() {
        assert!(matches!(shard_from_env_value(None), Ok(None)));
        assert!(matches!(shard_from_env_value(Some(" ")), Ok(None)));
        assert!(matches!(
            shard_from_env_value(Some("1/4")),
            Ok(Some((1, 4)))
        ));
        for bad in ["4/4", "1", "1/", "a/4", "0/0"] {
            assert!(shard_from_env_value(Some(bad)).is_err(), "{bad}");
        }
    }

    #[test]
    fn cache_key_follows_index_content() {
        use pulsar_core::aligner::{IndexContig, IndexTranscript};
        let key = |seed: u64, exon_end: u32| {
            let seq = (0..2_000u64)
                .map(|i| b"ACGT"[(pulsar_core::seq::mix64(i ^ seed) & 3) as usize])
                .collect();
            let ctg = [IndexContig {
                name: "chr1".into(),
                seq,
            }];
            let tx = [IndexTranscript {
                chrom_id: 0,
                strand: SpliceStrand::Forward,
                exons: vec![(100, exon_end), (900, 1_100)],
            }];
            shard_cache_key(&VariantSplicedIndex::build(&ctg, &[], &tx)).unwrap_or_default()
        };
        let base = key(1, 300);
        assert_ne!(base, "");
        assert_eq!(base, key(1, 300));
        assert_ne!(base, key(2, 300), "other FASTA");
        assert_ne!(base, key(1, 310), "other GTF");
    }

    #[test]
    fn giab_subsample_gate_rejects_low_recall_or_full_scale_under_500_tp() {
        use crate::h9_giab::{
            GiabVariantMetrics, HappySummaryMetrics, WhatshapCompareMetrics,
            evaluate_against_giab_truth,
        };
        use pulsar_core::phasing::NativePhasingReport;
        let ph = NativePhasingReport::default();
        let wh = WhatshapCompareMetrics {
            all_assessed_pairs: 50,
            switch_error_rate: 0.01,
            blockwise_hamming_rate: 0.01,
            ..WhatshapCompareMetrics::default()
        };
        let mut h = HappySummaryMetrics {
            snp_pass: GiabVariantMetrics {
                tp: 20,
                fp: 4,
                fn_count: 623,
                precision_pct: 83.33,
                recall_pct: 2.90,
                f1_pct: 5.60,
            },
            ..HappySummaryMetrics::default()
        };
        let r_low_rec = evaluate_against_giab_truth(
            &ph,
            (Some(&h), Some(&wh)),
            (10_000, 5_000),
            (3, 75_000, 75_000_000),
            (54_000, 15_000, 350.0),
        );
        assert!(!r_low_rec.gate_passed);
        h.snp_pass.recall_pct = 3.11;
        let r_pass_sub = evaluate_against_giab_truth(
            &ph,
            (Some(&h), Some(&wh)),
            (10_000, 5_000),
            (3, 75_000, 75_000_000),
            (54_000, 15_000, 350.0),
        );
        assert!(r_pass_sub.gate_passed);
        let r_fail_full = evaluate_against_giab_truth(
            &ph,
            (Some(&h), Some(&wh)),
            (10_000, 5_000),
            (3, 500_000, 500_000_000),
            (400_000, 150_000, 3500.0),
        );
        assert!(!r_fail_full.gate_passed);
    }

    #[test]
    fn cached_sample_with_zero_split_rows_round_trips() {
        // #359: rows hold zero-split retention rows; the header counts split junctions only.
        let row = |split_count: u32, s: u32| Fraser2JaccardRow {
            key: PackedJunctionKey::new(0, 1_000, 2_000 + s, SpliceStrand::Forward)
                .unwrap_or(PackedJunctionKey(0)),
            split_count,
            ambiguous_split: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: split_count,
            acceptor_split_sum: split_count,
            unsplit_donor: 4,
            unsplit_acceptor: 4,
            jaccard: 0.5,
        };
        let rows = vec![row(5, 0), row(0, 100)];
        let sample = PeWholeGenomeSample {
            sample_id: "S0".into(),
            total_fragments: 10,
            mapped_fragments: 9,
            spliced_fragments: 5,
            jaccard_junctions: crate::real_data::split_junctions(&rows),
            outrigger_se: 0,
            outrigger_mxe: 0,
            align_ms: 1.0,
            fragments_per_sec: 1.0,
        };
        let dir = std::env::temp_dir().join(format!("pulsar_h9_zero_split_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let item = ("S0".to_owned(), dir.join("S0_1.fq"), dir.join("S0_2.fq"));
        let _ = std::fs::write(&item.1, "reads");
        let _ = std::fs::write(&item.2, "reads");
        let batch = [item.clone()];
        save_cached_pe_batch((&dir, "k1"), &batch, &[(sample, rows)], true);
        let load =
            |key: &str| load_cached_pe_sample((&dir, key), &item, false).map(|(_, r)| r.len());
        assert_eq!(load("k1"), Some(2));
        assert_eq!(load("k2"), None, "another binary or index");
        assert_eq!(load("unknown"), None);
        let _ = std::fs::write(&item.1, "other reads");
        assert_eq!(load("k1"), None, "changed FASTQ");
        let _ = std::fs::remove_file(&item.1);
        assert_eq!(load("k1"), Some(2), "FASTQ removed after the checkpoint");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
