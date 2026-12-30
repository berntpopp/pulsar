//! Mixed-protocol pre-fit guard for cohort commands (`splice-screen`, `outrider`).

use std::collections::{BTreeMap, BTreeSet};

use crate::CliError;

/// Default protocol for tables without a trailing `protocol` column (short-read / legacy).
pub(crate) const DEFAULT_PROTOCOL: &str = "sr";

/// Inspect a table's header and rows for a `protocol` column.
///
/// - Absence of a `protocol` column means `"sr"`.
/// - Presence of a `protocol` column returns the single protocol present in non-empty data rows,
///   or `None` when the table has no data rows.
/// - A single table mixing multiple protocols is rejected immediately.
pub(crate) fn detect_table_protocol(text: &str) -> Result<Option<String>, CliError> {
    let mut lines = text.lines();
    let Some(header) = lines.next() else {
        return Ok(Some(String::from(DEFAULT_PROTOCOL)));
    };
    let Some(col) = header.split('\t').position(|h| h.trim() == "protocol") else {
        return Ok(Some(String::from(DEFAULT_PROTOCOL)));
    };
    let mut found: BTreeSet<&str> = BTreeSet::new();
    for (idx, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let val = line.split('\t').nth(col).map_or("", str::trim);
        if val.is_empty() {
            return Err(CliError::InvalidArgs(format!(
                "line {}: blank 'protocol' value in input table",
                idx + 2
            )));
        }
        found.insert(val);
    }
    match found.len() {
        0 => Ok(None),
        1 => Ok(found.into_iter().next().map(str::to_owned)),
        _ => {
            let list: Vec<&str> = found.into_iter().collect();
            Err(CliError::InvalidArgs(format!(
                "input table mixes multiple protocols ({})",
                list.join(", ")
            )))
        }
    }
}

/// Abort before fitting if a cohort mixes distinct protocols, unless `allow_mixed` is set.
#[expect(clippy::print_stderr, reason = "user-facing mixed-protocol warning")]
pub(crate) fn check_cohort_protocols(
    samples: &[(String, Option<String>)],
    allow_mixed: bool,
    cmd: &str,
) -> Result<(), CliError> {
    let mut by_proto: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for (name, proto) in samples {
        if let Some(p) = proto.as_deref() {
            by_proto.entry(p).or_default().push(name.as_str());
        }
    }
    if by_proto.len() <= 1 {
        return Ok(());
    }
    let summary: Vec<String> = by_proto
        .iter()
        .map(|(p, names)| {
            let preview: Vec<&str> = names.iter().copied().take(3).collect();
            let more = if names.len() > 3 { ", ..." } else { "" };
            format!("{p} ({}: {}{more})", names.len(), preview.join(", "))
        })
        .collect();
    let desc = summary.join("; ");
    if allow_mixed {
        eprintln!(
            "pulsar {cmd}: warning: mixing protocols in cohort ({desc}) because \
             --allow-mixed-protocol was set"
        );
        return Ok(());
    }
    Err(CliError::InvalidArgs(format!(
        "{cmd}: mixed protocols in cohort ({desc}); cohorts should use one protocol, or pass \
         --allow-mixed-protocol to override"
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn absent_protocol_column_defaults_to_sr() {
        let t = "gene_id\traw_fragments\nG1\t10\n";
        assert_eq!(
            detect_table_protocol(t).ok(),
            Some(Some(String::from("sr")))
        );
    }

    #[test]
    fn explicit_protocol_column_is_detected_and_mixed_file_rejected() {
        let lr = "gene_id\traw_fragments\tprotocol\nG1\t10\tont-drna\nG2\t5\tont-drna\n";
        assert_eq!(
            detect_table_protocol(lr).ok(),
            Some(Some(String::from("ont-drna")))
        );
        let empty = "gene_id\traw_fragments\tprotocol\n";
        assert_eq!(detect_table_protocol(empty).ok(), Some(None));
        let mixed = "gene_id\traw_fragments\tprotocol\nG1\t10\tont-drna\nG2\t5\thifi\n";
        assert!(detect_table_protocol(mixed).is_err());
        let trimmed_hdr = "gene_id\traw_fragments\tprotocol \nG1\t10\thifi\n";
        assert_eq!(
            detect_table_protocol(trimmed_hdr).ok(),
            Some(Some(String::from("hifi")))
        );
        let blank_cell = "gene_id\traw_fragments\tprotocol\nG1\t10\t\n";
        assert!(detect_table_protocol(blank_cell).is_err());
    }

    #[test]
    fn cohort_protocol_guard_rejects_mixed_unless_allowed() {
        let mut samples: Vec<(String, Option<String>)> = (0..25)
            .map(|i| (format!("SR{i}"), Some(String::from("sr"))))
            .collect();
        assert!(check_cohort_protocols(&samples, false, "outrider").is_ok());
        samples.push((String::from("LR0"), Some(String::from("ont-drna"))));
        let err = check_cohort_protocols(&samples, false, "outrider")
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
        assert!(err.contains("ont-drna") && err.contains("sr"), "{err}");
        assert!(err.contains("--allow-mixed-protocol"), "{err}");
        assert!(check_cohort_protocols(&samples, true, "outrider").is_ok());
    }
}
