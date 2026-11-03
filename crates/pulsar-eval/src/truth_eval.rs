//! Ground-truth simulation alignment & splice-junction evaluation (`truth.reads.tsv`, `truth.junctions.tsv`)
//! and honest locus/junction comparator metrics (`#7`, `#13`).

use std::collections::BTreeMap;
use std::path::Path;

use pulsar_io::error::IoError;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

pub use crate::cohort_screen::{
    JunctionSetComparison, LocusAgreementMetrics, compute_junction_set_comparison,
    compute_locus_agreement,
};
use crate::real_data::EvalError;

/// Stratified transcriptomic read class in ground-truth simulation benchmarks.
#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum TruthReadClass {
    Unspliced,
    Canonical,
    Novel,
    MicroExon,
    NagNag,
    VariantOverlapping,
}

impl TruthReadClass {
    /// Parse a read class label from `truth.reads.tsv` column 7 (with structural fallback).
    #[must_use]
    pub fn from_label_or_spans(
        label: &str,
        exon_spans: &[(u32, u32)],
        introns: &[(u32, u32)],
    ) -> Self {
        let lower = label.trim().to_ascii_lowercase();
        if lower.contains("micro") {
            Self::MicroExon
        } else if lower.contains("nagnag") {
            Self::NagNag
        } else if lower.contains("var") || lower.contains("snp") || lower.contains("indel") {
            Self::VariantOverlapping
        } else if lower.contains("novel") {
            Self::Novel
        } else if lower.contains("canon") {
            Self::Canonical
        } else if lower.contains("unspliced") {
            Self::Unspliced
        } else if introns.len() >= 2
            && exon_spans[1..exon_spans.len().saturating_sub(1)]
                .iter()
                .any(|&(s, e)| e.saturating_add(1).saturating_sub(s) <= 30)
        {
            Self::MicroExon
        } else if !introns.is_empty() {
            Self::Canonical
        } else {
            Self::Unspliced
        }
    }
}

/// Ground-truth simulated read record loaded from `truth.reads.tsv`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TruthReadRecord {
    pub name: String,
    pub mate: u8,
    pub chrom: String,
    pub pos_1b: u32,
    pub cigar: String,
    pub strand: char,
    pub class: TruthReadClass,
    pub base_positions: Vec<Option<u32>>,
    pub exon_spans: Vec<(u32, u32)>,
    pub introns: Vec<(u32, u32)>,
}

/// Ground-truth splice junction record (`1`-based closed intron interval `[donor_1b, acceptor_1b]`).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct TruthJunctionRecord {
    pub chrom: String,
    pub donor_1b: u32,
    pub acceptor_1b: u32,
    pub strand: char,
    pub class: TruthReadClass,
}

/// Read-level accuracy metrics within a single [`TruthReadClass`] stratum.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct StratifiedReadMetrics {
    pub total_reads: usize,
    pub mapped_reads: usize,
    pub exact_cigar_reads: usize,
    pub exact_cigar_rate: f64,
    pub exon_boundary_tol5bp_reads: usize,
    pub exon_boundary_tol5bp_rate: f64,
}

/// Precision, recall, and `F1` for splice junction discovery at a fixed coordinate tolerance.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct JunctionAccuracyMetrics {
    pub n_truth: usize,
    pub n_pred: usize,
    pub tp: usize,
    pub fp: usize,
    pub fn_count: usize,
    pub precision: f64,
    pub recall: f64,
    pub f1: f64,
}

/// Observed error rate calibration bin for a single `MAPQ` value.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MapqBinMetrics {
    pub total_reads: usize,
    pub error_reads: usize,
    pub error_rate: f64,
}

/// Complete ground-truth simulation evaluation report (`#7`, `#13`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TruthEvalReport {
    pub total_reads: usize,
    pub mapped_primary_reads: usize,
    pub unmapped_rate: f64,
    pub secondary_records: usize,
    pub supplementary_records: usize,
    pub read_start_tol5bp_correct: usize,
    pub read_start_tol5bp_rate: f64,
    pub read_exact_cigar_correct: usize,
    pub read_exact_cigar_rate: f64,
    pub read_exon_boundary_tol5bp_correct: usize,
    pub read_exon_boundary_tol5bp_rate: f64,
    pub truth_aligned_bases: usize,
    pub pred_aligned_bases: usize,
    pub correct_bases: usize,
    pub base_precision: f64,
    pub base_recall: f64,
    pub base_f1: f64,
    pub by_class: BTreeMap<TruthReadClass, StratifiedReadMetrics>,
    pub junctions_exact_0bp: JunctionAccuracyMetrics,
    pub junctions_relaxed_tol5bp: JunctionAccuracyMetrics,
    pub junctions_relaxed_tol10bp: JunctionAccuracyMetrics,
    pub junctions_support2_exact_0bp: JunctionAccuracyMetrics,
    pub junctions_support2_relaxed_tol10bp: JunctionAccuracyMetrics,
    pub mapq_calibration: BTreeMap<u8, MapqBinMetrics>,
    pub pass: bool,
}

#[inline]
#[expect(clippy::cast_precision_loss, reason = "counts fit in f64")]
fn ratio_f64(num: usize, den: usize) -> f64 {
    if den > 0 {
        (num as f64) / (den as f64)
    } else {
        0.0
    }
}

#[inline]
fn harmonic_f1(prec: f64, rec: f64) -> f64 {
    if prec + rec > 0.0 {
        2.0 * prec * rec / (prec + rec)
    } else {
        0.0
    }
}

/// Projected per-base coordinates, exon intervals, and intron intervals from a `CIGAR` string.
pub type CigarProjection = (Vec<Option<u32>>, Vec<(u32, u32)>, Vec<(u32, u32)>);

/// Project a `1`-based SAM `POS` and `CIGAR` string into per-base coordinates, exon spans, and introns.
#[must_use]
pub fn cigar_positions_and_spans(pos_1b: u32, cigar: &str) -> CigarProjection {
    let (mut bases, mut exons, mut introns) = (Vec::new(), Vec::new(), Vec::new());
    if cigar.is_empty() || cigar == "*" || pos_1b == 0 {
        return (bases, exons, introns);
    }
    let (mut g, mut span_start, mut num) = (pos_1b, pos_1b, 0u32);
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add(u32::from(b - b'0'));
            continue;
        }
        let n = num;
        num = 0;
        match b {
            b'M' | b'=' | b'X' => {
                bases.extend((g..g.saturating_add(n)).map(Some));
                g = g.saturating_add(n);
            }
            b'I' | b'S' => bases.resize(bases.len() + (n as usize), None),
            b'D' => g = g.saturating_add(n),
            b'N' => {
                if g > span_start {
                    exons.push((span_start, g - 1));
                }
                if n > 0 {
                    introns.push((g, g.saturating_add(n) - 1));
                }
                g = g.saturating_add(n);
                span_start = g;
            }
            _ => {}
        }
    }
    if g > span_start {
        exons.push((span_start, g - 1));
    }
    (bases, exons, introns)
}

/// Parse `truth.reads.tsv` text into [`TruthReadRecord`] items.
///
/// # Errors
/// Returns [`EvalError`] on malformed rows when strict parsing fails.
#[expect(
    clippy::unnecessary_wraps,
    reason = "Result signature kept for caller error propagation consistency"
)]
pub fn parse_truth_reads_tsv(tsv_text: &str) -> Result<Vec<TruthReadRecord>, EvalError> {
    let mut out = Vec::new();
    for (idx, raw_line) in tsv_text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if idx == 0 && matches!(cols.first().copied(), Some("name" | "read_id" | "qname")) {
            continue;
        }
        if cols.len() < 6 {
            continue;
        }
        let Ok(mate) = cols[1].parse::<u8>() else {
            continue;
        };
        let Ok(pos_1b) = cols[3].parse::<u32>() else {
            continue;
        };
        let strand = cols[5].chars().next().unwrap_or('+');
        let label = cols.get(6).copied().unwrap_or("none");
        let (base_positions, exon_spans, introns) = cigar_positions_and_spans(pos_1b, cols[4]);
        let class = TruthReadClass::from_label_or_spans(label, &exon_spans, &introns);
        out.push(TruthReadRecord {
            name: cols[0].to_owned(),
            mate,
            chrom: cols[2].to_owned(),
            pos_1b,
            cigar: cols[4].to_owned(),
            strand,
            class,
            base_positions,
            exon_spans,
            introns,
        });
    }
    Ok(out)
}

/// Parse `truth.junctions.tsv` text into [`TruthJunctionRecord`] items.
///
/// # Errors
/// Returns [`EvalError`] on malformed rows when strict parsing fails.
#[expect(
    clippy::unnecessary_wraps,
    reason = "Result signature kept for caller error propagation consistency"
)]
pub fn parse_truth_junctions_tsv(tsv_text: &str) -> Result<Vec<TruthJunctionRecord>, EvalError> {
    let mut out = Vec::new();
    for (idx, raw_line) in tsv_text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if idx == 0 && matches!(cols.first().copied(), Some("chrom" | "chr" | "contig")) {
            continue;
        }
        if cols.len() < 3 {
            continue;
        }
        let (Ok(donor_1b), Ok(acceptor_1b)) = (cols[1].parse::<u32>(), cols[2].parse::<u32>())
        else {
            continue;
        };
        let strand = cols.get(3).and_then(|s| s.chars().next()).unwrap_or('+');
        let label = cols.get(4).copied().unwrap_or("canonical");
        let class = TruthReadClass::from_label_or_spans(label, &[], &[(donor_1b, acceptor_1b)]);
        out.push(TruthJunctionRecord {
            chrom: cols[0].to_owned(),
            donor_1b,
            acceptor_1b,
            strand,
            class,
        });
    }
    Ok(out)
}

fn score_junction_set(
    pred: &BTreeMap<(String, u32, u32), usize>,
    truth: &FxHashSet<(String, u32, u32)>,
    min_support: usize,
    tol_bp: u32,
) -> JunctionAccuracyMetrics {
    let pred_set: Vec<(String, u32, u32)> = pred
        .iter()
        .filter(|&(_, &cnt)| cnt >= min_support)
        .map(|(k, _)| k.clone())
        .collect();
    let tp_pred = pred_set
        .iter()
        .filter(|(c, d, a)| {
            if tol_bp == 0 {
                truth.contains(&(c.clone(), *d, *a))
            } else {
                truth.iter().any(|(tc, td, ta)| {
                    tc == c && td.abs_diff(*d) <= tol_bp && ta.abs_diff(*a) <= tol_bp
                })
            }
        })
        .count();
    let tp_truth = truth
        .iter()
        .filter(|(tc, td, ta)| {
            pred_set
                .iter()
                .any(|(c, d, a)| c == tc && td.abs_diff(*d) <= tol_bp && ta.abs_diff(*a) <= tol_bp)
        })
        .count();
    let precision = ratio_f64(tp_pred, pred_set.len());
    let recall = ratio_f64(tp_truth, truth.len());
    JunctionAccuracyMetrics {
        n_truth: truth.len(),
        n_pred: pred_set.len(),
        tp: tp_pred,
        fp: pred_set.len().saturating_sub(tp_pred),
        fn_count: truth.len().saturating_sub(tp_truth),
        precision,
        recall,
        f1: harmonic_f1(precision, recall),
    }
}

#[derive(Default)]
struct SamAccum {
    seen: FxHashSet<(String, u8)>,
    n_sec: usize,
    n_sup: usize,
    start_tol5_ok: usize,
    exact_cigar_ok: usize,
    exon_tol5_ok: usize,
    pred_bases: usize,
    correct_bases: usize,
    pred_juncs: BTreeMap<(String, u32, u32), usize>,
    mapq_bins: BTreeMap<u8, (usize, usize)>,
}

fn record_class_and_mapq(
    by_class: &mut BTreeMap<TruthReadClass, StratifiedReadMetrics>,
    acc: &mut SamAccum,
    class: TruthReadClass,
    mapq: u8,
    (start_ok, exact_ok, exon_ok): (bool, bool, bool),
) {
    acc.start_tol5_ok += usize::from(start_ok);
    acc.exact_cigar_ok += usize::from(exact_ok);
    acc.exon_tol5_ok += usize::from(exon_ok);
    let cm = by_class.entry(class).or_default();
    cm.mapped_reads += 1;
    cm.exact_cigar_reads += usize::from(exact_ok);
    cm.exon_boundary_tol5bp_reads += usize::from(exon_ok);
    let mq = acc.mapq_bins.entry(mapq).or_insert((0, 0));
    mq.0 += 1;
    mq.1 += usize::from(!start_ok);
}

fn observe_sam_record(
    line: &str,
    truth_map: &FxHashMap<(String, u8), &TruthReadRecord>,
    by_class: &mut BTreeMap<TruthReadClass, StratifiedReadMetrics>,
    acc: &mut SamAccum,
) {
    let cols: Vec<&str> = line.splitn(12, '\t').collect();
    if cols.len() < 6 {
        return;
    }
    let Ok(flag) = cols[1].parse::<u16>() else {
        return;
    };
    if (flag & 256) != 0 || (flag & 2048) != 0 || (flag & 4) != 0 {
        acc.n_sec += usize::from((flag & 256) != 0);
        acc.n_sup += usize::from((flag & 2048) != 0);
        return;
    }
    let qname = cols[0]
        .strip_suffix("/1")
        .or_else(|| cols[0].strip_suffix("/2"))
        .unwrap_or(cols[0]);
    let mate = if (flag & 128) != 0 && (flag & 64) == 0 {
        2u8
    } else {
        1u8
    };
    let key = (qname.to_owned(), mate);
    let Some(&t) = truth_map.get(&key) else {
        return;
    };
    if !acc.seen.insert(key) {
        return;
    }
    let (chrom, pos_1b, mapq) = (
        cols[2],
        cols[3].parse::<u32>().unwrap_or(0),
        cols[4].parse::<u8>().unwrap_or(0),
    );
    let strand = if (flag & 16) != 0 { '-' } else { '+' };
    let (p_bases, p_exons, p_introns) = cigar_positions_and_spans(pos_1b, cols[5]);
    for (d, a) in p_introns {
        *acc.pred_juncs.entry((chrom.to_owned(), d, a)).or_insert(0) += 1;
    }
    acc.pred_bases += p_bases.iter().filter(|b| b.is_some()).count();
    let same_orient = chrom == t.chrom && strand == t.strand;
    let start_ok = same_orient && pos_1b.abs_diff(t.pos_1b) <= 5;
    let exact_ok =
        same_orient && pos_1b == t.pos_1b && p_bases == t.base_positions && p_exons == t.exon_spans;
    let exon_ok = same_orient
        && p_exons.len() == t.exon_spans.len()
        && p_exons
            .iter()
            .zip(&t.exon_spans)
            .all(|((ps, pe), (ts, te))| ps.abs_diff(*ts) <= 5 && pe.abs_diff(*te) <= 5);
    if chrom == t.chrom {
        acc.correct_bases += p_bases
            .iter()
            .zip(&t.base_positions)
            .filter(|(pa, tb)| tb.is_some() && pa == tb)
            .count();
    }
    record_class_and_mapq(by_class, acc, t.class, mapq, (start_ok, exact_ok, exon_ok));
}

/// Evaluate aligned SAM text against ground-truth simulated reads and optional truth junctions (`#7`, `#13`).
#[must_use]
pub fn evaluate_sam_against_truth(
    truth_reads: &[TruthReadRecord],
    truth_junctions: Option<&[TruthJunctionRecord]>,
    sam_text: &str,
) -> TruthEvalReport {
    let mut truth_map: FxHashMap<(String, u8), &TruthReadRecord> = FxHashMap::default();
    let mut truth_junc_set: FxHashSet<(String, u32, u32)> = FxHashSet::default();
    let mut by_class: BTreeMap<TruthReadClass, StratifiedReadMetrics> = BTreeMap::new();
    let mut truth_aligned_bases = 0usize;

    for r in truth_reads {
        truth_map.insert((r.name.clone(), r.mate), r);
        truth_aligned_bases += r.base_positions.iter().filter(|b| b.is_some()).count();
        by_class.entry(r.class).or_default().total_reads += 1;
        for &(d, a) in &r.introns {
            truth_junc_set.insert((r.chrom.clone(), d, a));
        }
    }
    if let Some(juncs) = truth_junctions {
        for j in juncs {
            truth_junc_set.insert((j.chrom.clone(), j.donor_1b, j.acceptor_1b));
        }
    }
    let mut acc = SamAccum::default();
    for line in sam_text.lines() {
        if !line.is_empty() && !line.starts_with('@') {
            observe_sam_record(line, &truth_map, &mut by_class, &mut acc);
        }
    }
    for cm in by_class.values_mut() {
        cm.exact_cigar_rate = ratio_f64(cm.exact_cigar_reads, cm.total_reads);
        cm.exon_boundary_tol5bp_rate = ratio_f64(cm.exon_boundary_tol5bp_reads, cm.total_reads);
    }
    finalize_truth_report(
        truth_reads.len(),
        truth_aligned_bases,
        &truth_junc_set,
        by_class,
        acc,
    )
}

fn finalize_truth_report(
    n_reads: usize,
    truth_aligned_bases: usize,
    truth_junc_set: &FxHashSet<(String, u32, u32)>,
    by_class: BTreeMap<TruthReadClass, StratifiedReadMetrics>,
    acc: SamAccum,
) -> TruthEvalReport {
    let mapped = acc.seen.len();
    let base_precision = ratio_f64(acc.correct_bases, acc.pred_bases);
    let base_recall = ratio_f64(acc.correct_bases, truth_aligned_bases);
    let base_f1 = harmonic_f1(base_precision, base_recall);
    let junctions_exact_0bp = score_junction_set(&acc.pred_juncs, truth_junc_set, 1, 0);
    let junctions_relaxed_tol5bp = score_junction_set(&acc.pred_juncs, truth_junc_set, 1, 5);
    let junctions_relaxed_tol10bp = score_junction_set(&acc.pred_juncs, truth_junc_set, 1, 10);
    let junctions_support2_exact_0bp = score_junction_set(&acc.pred_juncs, truth_junc_set, 2, 0);
    let junctions_support2_relaxed_tol10bp =
        score_junction_set(&acc.pred_juncs, truth_junc_set, 2, 10);
    let mapq_calibration = acc
        .mapq_bins
        .into_iter()
        .map(|(mq, (tot, err))| {
            (
                mq,
                MapqBinMetrics {
                    total_reads: tot,
                    error_reads: err,
                    error_rate: ratio_f64(err, tot),
                },
            )
        })
        .collect();
    let exon_rate = ratio_f64(acc.exon_tol5_ok, n_reads);
    let pass = base_f1 >= 0.95
        && exon_rate >= 0.90
        && (truth_junc_set.is_empty() || junctions_exact_0bp.f1 >= 0.90);

    TruthEvalReport {
        total_reads: n_reads,
        mapped_primary_reads: mapped,
        unmapped_rate: 1.0 - ratio_f64(mapped, n_reads),
        secondary_records: acc.n_sec,
        supplementary_records: acc.n_sup,
        read_start_tol5bp_correct: acc.start_tol5_ok,
        read_start_tol5bp_rate: ratio_f64(acc.start_tol5_ok, n_reads),
        read_exact_cigar_correct: acc.exact_cigar_ok,
        read_exact_cigar_rate: ratio_f64(acc.exact_cigar_ok, n_reads),
        read_exon_boundary_tol5bp_correct: acc.exon_tol5_ok,
        read_exon_boundary_tol5bp_rate: exon_rate,
        truth_aligned_bases,
        pred_aligned_bases: acc.pred_bases,
        correct_bases: acc.correct_bases,
        base_precision,
        base_recall,
        base_f1,
        by_class,
        junctions_exact_0bp,
        junctions_relaxed_tol5bp,
        junctions_relaxed_tol10bp,
        junctions_support2_exact_0bp,
        junctions_support2_relaxed_tol10bp,
        mapq_calibration,
        pass,
    }
}

/// Evaluate ground-truth simulation files (`truth.reads.tsv`, optional `truth.junctions.tsv`, and `aln.sam`) on disk.
///
/// # Errors
/// Returns [`EvalError`] if any file cannot be read or parsed.
pub fn evaluate_sam_files_against_truth(
    truth_reads_path: &Path,
    truth_junctions_path: Option<&Path>,
    sam_path: &Path,
) -> Result<TruthEvalReport, EvalError> {
    let reads_txt = std::fs::read_to_string(truth_reads_path).map_err(|source| {
        EvalError::Io(IoError::File {
            path: truth_reads_path.to_path_buf(),
            source,
        })
    })?;
    let sam_txt = std::fs::read_to_string(sam_path).map_err(|source| {
        EvalError::Io(IoError::File {
            path: sam_path.to_path_buf(),
            source,
        })
    })?;
    let truth_reads = parse_truth_reads_tsv(&reads_txt)?;
    let truth_juncs = if let Some(jp) = truth_junctions_path {
        let j_txt = std::fs::read_to_string(jp).map_err(|source| {
            EvalError::Io(IoError::File {
                path: jp.to_path_buf(),
                source,
            })
        })?;
        Some(parse_truth_junctions_tsv(&j_txt)?)
    } else {
        None
    };
    Ok(evaluate_sam_against_truth(
        &truth_reads,
        truth_juncs.as_deref(),
        &sam_txt,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_positions_matches_python_oracle_and_extracts_exons() {
        let (bases, exons, introns) = cigar_positions_and_spans(10, "2S3M1D2M5N1M1I");
        assert_eq!(
            bases,
            vec![
                None,
                None,
                Some(10),
                Some(11),
                Some(12),
                Some(14),
                Some(15),
                Some(21),
                None
            ]
        );
        assert_eq!(exons, vec![(10, 15), (21, 21)]);
        assert_eq!(introns, vec![(16, 20)]);
    }

    #[test]
    fn truth_eval_scores_base_read_stratified_and_exact_vs_relaxed_junctions() {
        let truth_reads_tsv = "\
name\tmate\tchrom\tpos\tcigar\tstrand\tclass
r_unspliced\t1\tchr22\t100\t50M\t+\tunspliced
r_canon\t1\tchr22\t200\t25M100N25M\t+\tcanonical
r_micro\t1\tchr22\t500\t20M100N6M100N20M\t+\tmicro-exon
r_nagnag\t1\tchr22\t900\t25M100N25M\t-\tnagnag
r_var\t1\tchr22\t1200\t20M1I29M\t+\tvariant-overlapping
";
        let truth_juncs_tsv = "\
chrom\tdonor_1b\tacceptor_1b\tstrand\tclass
chr22\t225\t324\t+\tcanonical
chr22\t520\t619\t+\tmicro-exon
chr22\t626\t725\t+\tmicro-exon
chr22\t925\t1024\t-\tnagnag
";
        // r_unspliced: exact match
        // r_canon: exact match
        // r_micro: exact match
        // r_nagnag: snapped by 3 bp at acceptor (pos 900, 25M103N22M3S -> intron 925..1027 vs truth 925..1024)
        // r_var: mapped at 1200 with 50M instead of 20M1I29M (start/end within 5bp, not exact CIGAR)
        let sam_text = "\
@HD\tVN:1.6\tSO:coordinate
r_unspliced/1\t64\tchr22\t100\t60\t50M\t*\t0\t0\t*\t*
r_canon/1\t64\tchr22\t200\t60\t25M100N25M\t*\t0\t0\t*\t*
r_micro/1\t64\tchr22\t500\t60\t20M100N6M100N20M\t*\t0\t0\t*\t*
r_nagnag/1\t80\tchr22\t900\t60\t25M103N22M3S\t*\t0\t0\t*\t*
r_var/1\t64\tchr22\t1200\t60\t50M\t*\t0\t0\t*\t*
";
        let reads = parse_truth_reads_tsv(truth_reads_tsv).unwrap_or_default();
        let juncs = parse_truth_junctions_tsv(truth_juncs_tsv).unwrap_or_default();
        let rep = evaluate_sam_against_truth(&reads, Some(&juncs), sam_text);

        assert_eq!(rep.total_reads, 5);
        assert_eq!(rep.mapped_primary_reads, 5);
        assert_eq!(rep.read_exact_cigar_correct, 3);
        assert_eq!(rep.read_exon_boundary_tol5bp_correct, 5);
        assert_eq!(rep.correct_bases, 191);
        assert_eq!(rep.truth_aligned_bases, 245);
        assert_eq!(rep.pred_aligned_bases, 243);
        assert!(rep.base_precision > 0.78 && rep.base_recall > 0.77 && rep.base_f1 > 0.78);

        // Exact (0 bp) junctions: 3 of 4 match (r_nagnag shifted by 3 bp fails exact 0bp!)
        assert_eq!(rep.junctions_exact_0bp.n_truth, 4);
        assert_eq!(rep.junctions_exact_0bp.tp, 3);
        assert_eq!(rep.junctions_exact_0bp.fp, 1);
        assert_eq!(rep.junctions_exact_0bp.fn_count, 1);

        // Relaxed (±10 bp) junctions: all 4 of 4 match within ±10 bp
        assert_eq!(rep.junctions_relaxed_tol10bp.tp, 4);
        assert!((rep.junctions_relaxed_tol10bp.f1 - 1.0).abs() < 1e-9);
        assert_stratified_classes(&rep);
    }

    fn assert_stratified_classes(rep: &TruthEvalReport) {
        assert_eq!(
            rep.by_class[&TruthReadClass::MicroExon].exact_cigar_reads,
            1
        );
        assert_eq!(rep.by_class[&TruthReadClass::NagNag].exact_cigar_reads, 0);
        assert_eq!(
            rep.by_class[&TruthReadClass::NagNag].exon_boundary_tol5bp_reads,
            1
        );
        assert_eq!(
            rep.by_class[&TruthReadClass::VariantOverlapping].exact_cigar_reads,
            0
        );
        assert_eq!(
            rep.by_class[&TruthReadClass::VariantOverlapping].exon_boundary_tol5bp_reads,
            1
        );
    }
}
