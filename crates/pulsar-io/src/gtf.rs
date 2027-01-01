//! GTF (`exon` feature) parser extracting spliced transcript models and annotated introns.

use std::collections::BTreeMap;
use std::io::BufRead;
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

/// Parse all transcript exon chains from a GTF (`.gtf` / `.gtf.gz`). Unusable `exon` rows are
/// skipped with one warning that gives their number.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure.
#[expect(clippy::print_stderr, reason = "user-facing warning")]
pub fn read_gtf_transcripts(path: &Path) -> Result<Vec<TranscriptModel>, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::with_capacity(512);
    let mut by_tx: FxHashMap<String, Vec<TranscriptModel>> = FxHashMap::default();
    let mut skipped = 0usize;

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
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() || trimmed.starts_with('#') {
            continue;
        }
        skipped += usize::from(parse_gtf_exon_row(trimmed, &mut by_tx).is_none());
    }
    if skipped > 0 {
        eprintln!(
            "[pulsar::warning] {}: skipped {skipped} unusable row(s) (not tab-separated, bad coordinates, or an exon without transcript_id)",
            path.display()
        );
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

/// Gene ids ranked by their first `exon` row, the order of STAR's gene table.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure.
pub fn read_gtf_gene_order(path: &Path) -> Result<BTreeMap<String, usize>, IoError> {
    let mut order = BTreeMap::new();
    for line in BufRead::lines(open_maybe_gzip(path)?) {
        let line = line.map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })?;
        let mut c = line.splitn(9, '\t').skip(2);
        if let (Some("exon"), Some(attrs)) = (c.next(), c.nth(5))
            && let Some(id) = ["gene_id", "transcript_id"]
                .iter()
                .find_map(|k| extract_gtf_attr(attrs, k))
            && !order.contains_key(id)
        {
            order.insert(id.to_owned(), order.len());
        }
    }
    Ok(order)
}

/// Add an `exon` row to `by_tx`; other features are ignored. `None` if the row is unusable.
fn parse_gtf_exon_row(
    row: &str,
    by_tx: &mut FxHashMap<String, Vec<TranscriptModel>>,
) -> Option<()> {
    let mut c = row.splitn(9, '\t');
    let (chr, feat) = (c.next()?, c.nth(1)?);
    if feat != "exon" {
        return Some(());
    }
    let (start_s, end_s, strand_s, attrs) = (c.next()?, c.next()?, c.nth(1)?, c.nth(1)?);
    let (start_1b, end_1b) = (start_s.parse::<u32>().ok()?, end_s.parse::<u32>().ok()?);
    if start_1b == 0 || end_1b < start_1b {
        return None;
    }
    let tx_id = extract_gtf_attr(attrs, "transcript_id")?;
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
        return Some(());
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
    Some(())
}

/// The value of `key`. A `;` inside quotes belongs to the value; a quote opens a value only after a
/// blank or `=`, so the name `5" end` hides nothing. If the quotes do not pair up, every `;` ends an
/// attribute.
fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    let paired = attrs.matches('"').count() & 1 == 0;
    let (mut quoted, mut prev) = (false, ' ');
    let ends = |c: char| {
        if c == '"' {
            quoted = !quoted && matches!(prev, ' ' | '\t' | '=');
        }
        prev = c;
        c == ';' && !(quoted && paired)
    };
    for part in attrs.split(ends) {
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

const PIDX_TX_MAGIC: &[u8; 8] = b"PTXC0001";

/// Serialize [`QuantTranscript`] records and the source GTF byte length into a `.pidx` metadata trailer.
#[must_use]
#[expect(clippy::cast_possible_truncation, reason = "IDs < 64KB, counts < 4B")]
pub fn encode_quant_transcripts_meta(gtf_len: u64, q_txs: &[QuantTranscript]) -> Vec<u8> {
    let mut out = Vec::with_capacity(20 + q_txs.len() * 64);
    out.extend_from_slice(PIDX_TX_MAGIC);
    out.extend_from_slice(&gtf_len.to_le_bytes());
    out.extend_from_slice(&(q_txs.len() as u32).to_le_bytes());
    for q in q_txs {
        out.push(q.chrom_id);
        out.push(q.strand as u8);
        for s in [&q.transcript_id, &q.gene_id, &q.gene_name] {
            let b = s.as_bytes();
            let n = b.len().min(usize::from(u16::MAX));
            out.extend_from_slice(&(n as u16).to_le_bytes());
            out.extend_from_slice(&b[..n]);
        }
        out.extend_from_slice(&(q.exons.len() as u32).to_le_bytes());
        for &(start, end) in &q.exons {
            out.extend_from_slice(&start.to_le_bytes());
            out.extend_from_slice(&end.to_le_bytes());
        }
    }
    out
}

/// Decode the [`QuantTranscript`] records of a `.pidx` metadata section (`None` if malformed).
#[must_use]
pub fn decode_quant_transcripts_meta(meta: &[u8]) -> Option<Vec<QuantTranscript>> {
    if meta.len() < 20 || &meta[..8] != PIDX_TX_MAGIC {
        return None;
    }
    let count = u32::from_le_bytes(meta[16..20].try_into().ok()?) as usize;
    let mut pos = 20usize;
    let mut out = Vec::with_capacity(count.min(524_288));
    for _ in 0..count {
        let &chrom_id = meta.get(pos)?;
        let strand = match *meta.get(pos + 1)? {
            1 => SpliceStrand::Forward,
            2 => SpliceStrand::Reverse,
            3 => SpliceStrand::NonCanonical,
            _ => SpliceStrand::Unknown,
        };
        pos += 2;
        let transcript_id = read_meta_str(meta, &mut pos)?;
        let gene_id = read_meta_str(meta, &mut pos)?;
        let gene_name = read_meta_str(meta, &mut pos)?;
        let n_ex = u32::from_le_bytes(meta.get(pos..pos + 4)?.try_into().ok()?) as usize;
        pos += 4;
        let mut exons = Vec::with_capacity(n_ex.min(4_096));
        for _ in 0..n_ex {
            let s = u32::from_le_bytes(meta.get(pos..pos + 4)?.try_into().ok()?);
            let e = u32::from_le_bytes(meta.get(pos + 4..pos + 8)?.try_into().ok()?);
            pos += 8;
            exons.push((s, e));
        }
        out.push(QuantTranscript {
            transcript_id,
            gene_id,
            gene_name,
            chrom_id,
            strand,
            exons,
        });
    }
    (pos == meta.len()).then_some(out)
}

fn read_meta_str(meta: &[u8], pos: &mut usize) -> Option<String> {
    let n = u16::from_le_bytes(meta.get(*pos..*pos + 2)?.try_into().ok()?) as usize;
    *pos += 2;
    let s = core::str::from_utf8(meta.get(*pos..*pos + n)?)
        .ok()?
        .to_owned();
    *pos += n;
    Some(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_semicolon_inside_quotes_belongs_to_the_value() {
        let attrs = "gene_id \"GE;NE1\"; note \"x; transcript_id T0\"; transcript_id \"T1\";";
        assert_eq!(extract_gtf_attr(attrs, "gene_id"), Some("GE;NE1"));
        assert_eq!(extract_gtf_attr(attrs, "transcript_id"), Some("T1"));
        assert_eq!(
            extract_gtf_attr("transcript_id=T2;x=1", "transcript_id"),
            Some("T2")
        );
    }

    /// IO-R5: these rows were dropped, as their `transcript_id` seemed to be inside quotes.
    #[test]
    fn stray_quotes_do_not_hide_the_attributes_after_them() {
        let tx = |a: &str| extract_gtf_attr(a, "transcript_id").map(str::to_owned);
        for attrs in [
            r#"gene_name "5" end"; transcript_id "T1""#,
            r#"gene_name "5" end"; transcript_id "T1"; product "3" end";"#,
            r#"note 5" a; transcript_id "T1"; x 3";"#,
            r#"gene_name "abc; transcript_id "T1";"#,
            r#"note "say "x; y" now" ; transcript_id "T1" ;"#,
            r#"note "é;"; transcript_id "T1""#,
        ] {
            assert_eq!(tx(attrs).as_deref(), Some("T1"), "{attrs}");
        }
        let name = r#"gene_name "5" end"; transcript_id "T1"; x "3" end";"#;
        assert_eq!(extract_gtf_attr(name, "gene_name"), Some("5\" end"));
        assert_eq!(tx(r#"note "x; transcript_id T0"; gene_id "G";"#), None);
    }

    #[test]
    fn gtf_preserves_trailing_empty_tab_columns() {
        let p = std::env::temp_dir().join(format!("pulsar_gtf_tab_{}.gtf", std::process::id()));
        let gtf = "chr1\t.\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\t\r\n\
                   chr1\t.\texon\t301\t400\t.\t+\t.\t\n";
        std::fs::write(&p, gtf).unwrap_or_default();
        let txs = read_gtf_transcripts(&p).unwrap_or_default();
        let _ = std::fs::remove_file(&p);
        assert_eq!(txs.len(), 1);
        assert_eq!(
            txs[0].exons,
            vec![ExonInterval {
                start: 100,
                end: 200
            }]
        );
    }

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
        let mut map = FxHashMap::default();
        map.insert("chr1".to_owned(), 0u8);
        let q = to_quant_transcripts(&txs, &map);
        let meta = encode_quant_transcripts_meta(1_234, &q);
        assert_eq!(decode_quant_transcripts_meta(&meta), Some(q));
        assert_eq!(decode_quant_transcripts_meta(&meta[..meta.len() - 1]), None);
    }
}
