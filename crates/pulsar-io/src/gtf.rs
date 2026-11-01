//! GTF (`exon` feature) parser extracting spliced transcript models and annotated introns.

use std::path::Path;

use pulsar_core::splicing::SpliceStrand;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::error::{IoError, open_maybe_gzip};

/// 0-based half-open exon `[start, end)`.
#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ExonInterval {
    pub start: u32,
    pub end: u32,
}

/// Multi-exon or single-exon transcript model assembled from GTF `exon` rows.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TranscriptModel {
    pub transcript_id: String,
    pub chrom: String,
    pub strand: SpliceStrand,
    pub exons: Vec<ExonInterval>,
}

/// Deduplicated annotated splice junction `[donor_pos, acceptor_pos)` (0-based half-open).
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct AnnotatedJunction {
    pub chrom: String,
    pub donor_pos: u32,
    pub acceptor_pos: u32,
    pub strand: SpliceStrand,
}

/// Parse all transcript exon chains and deduplicated annotated introns from a GTF (`.gtf` / `.gtf.gz`).
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or malformed coordinate fields.
pub fn read_gtf_transcripts(
    path: &Path,
) -> Result<(Vec<TranscriptModel>, Vec<AnnotatedJunction>), IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let mut by_tx: FxHashMap<String, TranscriptModel> = FxHashMap::default();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_gtf_exon_row(trimmed, &mut by_tx);
    }

    let mut transcripts: Vec<TranscriptModel> = by_tx.into_values().collect();
    transcripts.sort_unstable_by(|a, b| a.transcript_id.cmp(&b.transcript_id));

    let mut junc_set: FxHashSet<AnnotatedJunction> = FxHashSet::default();
    for tx in &mut transcripts {
        tx.exons.sort_unstable();
        tx.exons.dedup();
        for pair in tx.exons.windows(2) {
            if pair[0].end < pair[1].start {
                junc_set.insert(AnnotatedJunction {
                    chrom: tx.chrom.clone(),
                    donor_pos: pair[0].end,
                    acceptor_pos: pair[1].start,
                    strand: tx.strand,
                });
            }
        }
    }

    let mut junctions: Vec<AnnotatedJunction> = junc_set.into_iter().collect();
    junctions.sort_unstable();
    Ok((transcripts, junctions))
}

fn parse_gtf_exon_row(row: &str, by_tx: &mut FxHashMap<String, TranscriptModel>) {
    let mut cols = row.splitn(9, '\t');
    let (
        Some(chrom),
        Some(_src),
        Some(feat),
        Some(start_field),
        Some(end_field),
        _,
        Some(strand_field),
        _,
        Some(attrs),
    ) = (
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
        cols.next(),
    )
    else {
        return;
    };
    if feat != "exon" {
        return;
    }
    let (Ok(start_1b), Ok(end_1b)) = (start_field.parse::<u32>(), end_field.parse::<u32>()) else {
        return;
    };
    if start_1b == 0 || end_1b < start_1b {
        return;
    }
    let Some(tx_id) = extract_gtf_attr(attrs, "transcript_id") else {
        return;
    };
    let strand = match strand_field {
        "+" => SpliceStrand::Forward,
        "-" => SpliceStrand::Reverse,
        _ => SpliceStrand::Unknown,
    };
    let entry = by_tx
        .entry(tx_id.to_owned())
        .or_insert_with(|| TranscriptModel {
            transcript_id: tx_id.to_owned(),
            chrom: chrom.to_owned(),
            strand,
            exons: Vec::new(),
        });
    entry.exons.push(ExonInterval {
        start: start_1b - 1,
        end: end_1b,
    });
}

fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix(key) {
            let val = rest.trim().trim_matches('"');
            if !val.is_empty() {
                return Some(val);
            }
        }
    }
    None
}
