//! Shared `<sample>=<path>` and `--samplesheet <tsv>` parsing for `outrider` and `splice-screen`.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use crate::CliError;
use crate::cohort_out::file_err;

/// Role of a sample in a cohort command.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SampleRole {
    Case,
    Panel,
}

/// Parse one positional or `--panel` `<sample>=<path>` argument.
pub(crate) fn parse_sample_spec(spec: &str, kind: &str) -> Result<(String, PathBuf), CliError> {
    let (name, path) = spec.split_once('=').ok_or_else(|| {
        CliError::InvalidArgs(format!("expected <sample>=<{kind}>, got '{spec}'"))
    })?;
    if name.is_empty() || path.is_empty() {
        return Err(CliError::InvalidArgs(format!(
            "expected non-empty <sample>=<{kind}>, got '{spec}'"
        )));
    }
    Ok((name.to_owned(), PathBuf::from(path)))
}

fn parse_role(raw: &str, sheet: &Path, line_no: usize) -> Result<SampleRole, CliError> {
    match raw {
        "case" => Ok(SampleRole::Case),
        "panel" => Ok(SampleRole::Panel),
        other => Err(CliError::InvalidArgs(format!(
            "{}:{line_no}: unknown role '{other}' (expected case | panel)",
            sheet.display()
        ))),
    }
}

fn resolve_sheet_path(parent: &Path, raw: &str) -> PathBuf {
    let p = Path::new(raw);
    if p.is_absolute() || parent.as_os_str().is_empty() {
        p.to_path_buf()
    } else {
        parent.join(p)
    }
}

/// Named sample inputs `(sample_name, table_path)`.
pub(crate) type SampleList = Vec<(String, PathBuf)>;

/// Parse a headered TSV samplesheet (`sample`, `path`, optional `role = case|panel`).
/// Relative paths resolve against the sheet's parent directory.
pub(crate) fn load_samplesheet(sheet: &Path) -> Result<(SampleList, SampleList), CliError> {
    let text = fs::read_to_string(sheet).map_err(|e| file_err(sheet, e))?;
    parse_samplesheet_str(&text, sheet)
}

fn parse_samplesheet_str(text: &str, sheet: &Path) -> Result<(SampleList, SampleList), CliError> {
    let mut lines = text.lines().enumerate();
    let Some((_, header_line)) = lines.next() else {
        return Err(CliError::InvalidArgs(format!(
            "{}: empty samplesheet (expected header with columns 'sample' and 'path')",
            sheet.display()
        )));
    };
    let head: Vec<&str> = header_line.split('\t').map(str::trim).collect();
    let col = |name: &str| {
        head.iter().position(|h| *h == name).ok_or_else(|| {
            CliError::InvalidArgs(format!(
                "{}: samplesheet lacks column '{name}'",
                sheet.display()
            ))
        })
    };
    let (sample_col, path_col) = (col("sample")?, col("path")?);
    let role_col = head.iter().position(|h| *h == "role");
    let parent = sheet.parent().unwrap_or_else(|| Path::new(""));
    let (mut cases, mut panel) = (Vec::new(), Vec::new());
    for (idx, line) in lines {
        if line.trim().is_empty() {
            continue;
        }
        let line_no = idx + 1;
        let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
        let name = fields.get(sample_col).copied().unwrap_or_default();
        let raw_path = fields.get(path_col).copied().unwrap_or_default();
        if name.is_empty() || raw_path.is_empty() {
            return Err(CliError::InvalidArgs(format!(
                "{}:{line_no}: empty sample or path in samplesheet",
                sheet.display()
            )));
        }
        let role = match role_col {
            Some(c) => parse_role(fields.get(c).copied().unwrap_or_default(), sheet, line_no)?,
            None => SampleRole::Case,
        };
        let entry = (name.to_owned(), resolve_sheet_path(parent, raw_path));
        match role {
            SampleRole::Case => cases.push(entry),
            SampleRole::Panel => panel.push(entry),
        }
    }
    Ok((cases, panel))
}

/// Sort by name, so that no result depends on the order the samples were given in; returns the given
/// position of each sorted sample.
pub(crate) fn sort_by_name(samples: &mut SampleList) -> Vec<usize> {
    let mut given: Vec<_> = std::mem::take(samples).into_iter().enumerate().collect();
    given.sort_by(|a, b| a.1.0.cmp(&b.1.0));
    let rank;
    (rank, *samples) = given.into_iter().unzip();
    rank
}

/// Reject duplicate input paths across reported and panel samples.
pub(crate) fn check_unique_paths<'a>(
    samples: impl IntoIterator<Item = &'a (String, PathBuf)>,
) -> Result<(), CliError> {
    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();
    for (name, path) in samples {
        let key = fs::canonicalize(path).unwrap_or_else(|_| path.clone());
        if !seen.insert(key) {
            return Err(CliError::InvalidArgs(format!(
                "duplicate sample path '{}' (sample '{name}')",
                path.display()
            )));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samplesheet_resolves_relative_paths_and_roles() {
        let dir = std::env::temp_dir().join(format!("pulsar_sheet_ok_{}", std::process::id()));
        let sub = dir.join("nested");
        let _ = fs::create_dir_all(&sub);
        let sheet = sub.join("cohort.tsv");
        let abs = dir.join("abs.tsv");
        let body = format!(
            "path\tsample\trole\nrel/a.tsv\tA\tcase\n{}\tB\tpanel\n\n",
            abs.display()
        );
        fs::write(&sheet, body).expect("write sheet");
        let (cases, panel) = load_samplesheet(&sheet).expect("load sheet");
        assert_eq!(cases, vec![(String::from("A"), sub.join("rel/a.tsv"))]);
        assert_eq!(panel, vec![(String::from("B"), abs)]);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn samplesheet_defaults_missing_role_to_case_and_rejects_bad_rows() {
        let p = Path::new("dir/s.tsv");
        let (cases, panel) =
            parse_samplesheet_str("sample\tpath\nS1\ta.tsv\nS2\tb.tsv\n", p).expect("no role");
        assert_eq!(cases.len(), 2);
        assert_eq!(panel, []);
        assert_eq!(cases[0].1, PathBuf::from("dir/a.tsv"));

        for bad in [
            "",
            "sample\tfile\nS1\ta.tsv\n",
            "sample\tpath\trole\nS1\ta.tsv\tcontrol\n",
            "sample\tpath\trole\nS1\ta.tsv\t\n",
            "sample\tpath\n\ta.tsv\n",
            "sample\tpath\nS1\t\n",
        ] {
            assert!(parse_samplesheet_str(bad, p).is_err(), "accepted: {bad:?}");
        }
    }

    #[test]
    fn check_unique_paths_rejects_duplicates() {
        let samples = vec![
            (String::from("A"), PathBuf::from("x/a.tsv")),
            (String::from("B"), PathBuf::from("x/a.tsv")),
        ];
        let msg = check_unique_paths(&samples)
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
        assert!(msg.contains("duplicate sample path"), "{msg}");
    }
}
