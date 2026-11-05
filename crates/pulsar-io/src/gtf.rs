//! GTF (`exon` feature) parser extracting spliced transcript models and annotated introns.

use std::path::Path;

use pulsar_core::quant::QuantTranscript;
use pulsar_core::splicing::SpliceStrand;
use rustc_hash::FxHashMap;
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
    pub gene_id: String,
    pub gene_name: String,
    pub chrom: String,
    pub strand: SpliceStrand,
    pub exons: Vec<ExonInterval>,
}

/// Convert parsed [`TranscriptModel`] records into [`QuantTranscript`] records using `chrom_map`.
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-io"
)]
pub fn to_quant_transcripts(
    models: &[TranscriptModel],
    chrom_map: &FxHashMap<String, u8>,
) -> Vec<QuantTranscript> {
    models
        .iter()
        .filter_map(|m| {
            chrom_map.get(&m.chrom).map(|&chrom_id| QuantTranscript {
                transcript_id: m.transcript_id.clone(),
                gene_id: m.gene_id.clone(),
                gene_name: m.gene_name.clone(),
                chrom_id,
                strand: m.strand,
                exons: m.exons.iter().map(|e| (e.start, e.end)).collect(),
            })
        })
        .collect()
}

/// Parse all transcript exon chains from a GTF (`.gtf` / `.gtf.gz`).
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or malformed coordinate fields.
pub fn read_gtf_transcripts(path: &Path) -> Result<Vec<TranscriptModel>, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let mut by_tx: FxHashMap<String, Vec<TranscriptModel>> = FxHashMap::default();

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

    let mut transcripts: Vec<TranscriptModel> = by_tx.into_values().flatten().collect();
    transcripts.sort_unstable_by(|a, b| {
        (&a.transcript_id, &a.chrom, a.strand as u8).cmp(&(
            &b.transcript_id,
            &b.chrom,
            b.strand as u8,
        ))
    });
    for tx in &mut transcripts {
        tx.exons.sort_unstable();
        tx.exons.dedup_by(|cur, prev| {
            cur.start <= prev.end && {
                prev.end = prev.end.max(cur.end);
                true
            }
        });
    }
    Ok(transcripts)
}

fn parse_gtf_exon_row(row: &str, by_tx: &mut FxHashMap<String, Vec<TranscriptModel>>) {
    let mut c = row.splitn(9, '\t');
    let (Some(chr), Some(feat), Some(start_s), Some(end_s), Some(strand_s), Some(attrs)) =
        (c.next(), c.nth(1), c.next(), c.next(), c.nth(1), c.nth(1))
    else {
        return;
    };
    if feat != "exon" {
        return;
    }
    let (Ok(start_1b), Ok(end_1b)) = (start_s.parse::<u32>(), end_s.parse::<u32>()) else {
        return;
    };
    if start_1b == 0 || end_1b < start_1b {
        return;
    }
    let Some(tx_id) = extract_gtf_attr(attrs, "transcript_id") else {
        return;
    };
    let interval = ExonInterval {
        start: start_1b - 1,
        end: end_1b,
    };
    let strand = match strand_s {
        "+" => SpliceStrand::Forward,
        "-" => SpliceStrand::Reverse,
        _ => SpliceStrand::Unknown,
    };
    if let Some(models) = by_tx.get_mut(tx_id)
        && let Some(existing) = models
            .iter_mut()
            .find(|m| m.chrom == chr && m.strand == strand)
    {
        existing.exons.push(interval);
        return;
    }
    let gene_id = extract_gtf_attr(attrs, "gene_id").unwrap_or(tx_id);
    let gene_name = extract_gtf_attr(attrs, "gene_name").unwrap_or(gene_id);
    let mut model = TranscriptModel {
        transcript_id: tx_id.to_owned(),
        gene_id: gene_id.to_owned(),
        gene_name: gene_name.to_owned(),
        chrom: chr.to_owned(),
        strand,
        exons: vec![interval],
    };
    if let Some(models) = by_tx.get_mut(tx_id) {
        let suffix = if models.iter().any(|m| m.chrom == chr) {
            format!("{chr}_{strand_s}")
        } else {
            chr.to_owned()
        };
        model.transcript_id = format!("{tx_id}_{suffix}");
        models.push(model);
    } else {
        by_tx.insert(tx_id.to_owned(), vec![model]);
    }
}

fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix(key)
            && (rest.starts_with(char::is_whitespace) || rest.starts_with('='))
        {
            let val = rest.trim_start_matches([' ', '\t', '=']).trim_matches('"');
            if !val.is_empty() {
                return Some(val);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gtf_merges_overlapping_exons_within_transcript() {
        let p = std::env::temp_dir().join(format!("pulsar_gtf_ov_{}.gtf", std::process::id()));
        let gtf = "chr1\t.\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
                   chr1\t.\texon\t150\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
                   chr1\t.\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n";
        std::fs::write(&p, gtf).unwrap_or_default();
        let txs = read_gtf_transcripts(&p).unwrap_or_default();
        let _ = std::fs::remove_file(&p);
        assert_eq!(txs.len(), 1);
        assert_eq!(
            txs[0].exons,
            vec![
                ExonInterval {
                    start: 100,
                    end: 250
                },
                ExonInterval {
                    start: 300,
                    end: 400
                },
            ]
        );
    }
}
