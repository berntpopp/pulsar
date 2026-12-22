//! Rare cis-variants (SNVs, indels, SVs) and their carriers from a multi-sample cohort VCF.

use std::path::Path;

use pulsar_core::causal_splice::{CisVariantCandidate, SvType};
use rustc_hash::FxHashMap;

use crate::error::{IoError, open_maybe_gzip};
use crate::vcf::map_vcf_samples;

#[derive(Default)]
struct VcfInfoFields {
    af: Option<f64>,
    ac: Option<u32>,
    an: Option<u32>,
    sv_type: SvType,
    end_1b: Option<u32>,
    sv_len: Option<i32>,
}

/// `SVTYPE` value or symbolic allele, with an optional subtype (`<INS:ME:ALU>`, `<DUP:TANDEM>`).
fn parse_sv_tag(s: &str) -> SvType {
    let tag = s.trim_matches(['<', '>']);
    match tag.split_once(':').map_or(tag, |(class, _)| class) {
        "DEL" => SvType::Del,
        "DUP" | "CNV" => SvType::Dup,
        "INV" => SvType::Inv,
        "INS" => SvType::Ins,
        _ => SvType::None,
    }
}

fn parse_vcf_info(info_str: &str, alt_str: &str, alt_idx_0b: usize) -> VcfInfoFields {
    let mut info = VcfInfoFields {
        sv_type: parse_sv_tag(alt_str),
        ..VcfInfoFields::default()
    };
    for (k, v) in info_str.split(';').filter_map(|t| t.split_once('=')) {
        let by_alt = v.split(',').nth(alt_idx_0b).unwrap_or(v);
        let first = v.split(',').next().unwrap_or(v);
        match k {
            "AF" => info.af = by_alt.parse::<f64>().ok(),
            "AC" => info.ac = by_alt.parse::<u32>().ok(),
            "AN" => info.an = first.parse::<u32>().ok(),
            "SVTYPE" if info.sv_type == SvType::None => info.sv_type = parse_sv_tag(first),
            "END" => info.end_1b = first.parse::<u32>().ok(),
            "SVLEN" => info.sv_len = by_alt.parse::<i32>().ok(),
            _ => {}
        }
    }
    info
}

fn resolve_chrom_id(chrom: &str, chrom_lookup: &FxHashMap<String, u8>) -> Option<u8> {
    chrom_lookup
        .get(chrom)
        .copied()
        .or_else(|| chrom_lookup.get(chrom.strip_prefix("chr")?).copied())
        .or_else(|| chrom_lookup.get(&format!("chr{chrom}")).copied())
}

fn parse_gt_zygosity(col_val: &str, gt_idx: usize, target_allele: u8) -> (u8, u32, u32) {
    let Some(gt) = col_val.split(':').nth(gt_idx).map(str::trim) else {
        return (0, 0, 0);
    };
    let (mut alt_cnt, mut tot_cnt) = (0u8, 0u32);
    for a_idx in gt.split(['/', '|']).filter_map(|a| a.parse::<u8>().ok()) {
        tot_cnt += 1;
        alt_cnt = alt_cnt.saturating_add(u8::from(a_idx == target_allele));
    }
    let zyg = if tot_cnt == 1 && alt_cnt == 1 {
        2
    } else {
        alt_cnt.min(2)
    };
    (zyg, u32::from(alt_cnt), tot_cnt)
}

fn extract_cohort_carriers(
    cols: &[&str],
    sample_map: &[(usize, usize)],
    target_allele: u8,
) -> (Vec<(usize, u8)>, u32, u32) {
    let Some(gt_idx) = cols
        .get(8)
        .and_then(|f| f.split(':').position(|k| k == "GT"))
    else {
        return (Vec::new(), 0, 0);
    };
    let (mut carriers, mut ac, mut an) = (Vec::new(), 0u32, 0u32);
    for &(col_idx, sample_idx) in sample_map {
        if let Some(&val) = cols.get(col_idx) {
            let (zyg, alt_c, called) = parse_gt_zygosity(val, gt_idx, target_allele);
            (an, ac) = (an + called, ac + alt_c);
            if zyg > 0 {
                carriers.push((sample_idx, zyg));
            }
        }
    }
    carriers.sort_unstable_by_key(|&(s, _)| s);
    (carriers, ac, an)
}

fn parse_cohort_cis_row(
    row: &str,
    chrom_lookup: &FxHashMap<String, u8>,
    sample_map: &[(usize, usize)],
    max_af: f64,
    out: &mut Vec<CisVariantCandidate>,
) {
    let cols: Vec<&str> = row.split('\t').collect();
    if cols.len() < 8 || !matches!(cols[6], "PASS" | "." | "") {
        return;
    }
    let (Some(chrom_id), Ok(pos_1b)) = (
        resolve_chrom_id(cols[0], chrom_lookup),
        cols[1].parse::<u32>(),
    ) else {
        return;
    };
    if pos_1b == 0 || cols[3].is_empty() || cols[4].is_empty() {
        return;
    }
    let (pos_0b, alts) = (
        pos_1b - 1,
        cols[4].split(',').map(str::trim).collect::<Vec<_>>(),
    );
    for (alt_idx_0b, &alt_str) in alts.iter().enumerate() {
        let Ok(target_allele) = u8::try_from(alt_idx_0b + 1) else {
            break;
        };
        if alt_str.is_empty() || alt_str == "*" {
            continue;
        }
        let (carriers, alt_sum, called_sum) =
            extract_cohort_carriers(&cols, sample_map, target_allele);
        if !sample_map.is_empty() && carriers.is_empty() {
            continue;
        }
        let info = parse_vcf_info(cols[7], alt_str, alt_idx_0b);
        let af = info
            .af
            .or_else(|| Some(f64::from(info.ac?) / f64::from(info.an.filter(|&n| n > 0)?)))
            .unwrap_or_else(|| f64::from(alt_sum) / f64::from(called_sum.max(1)));
        if af > max_af {
            continue;
        }
        let (ref_allele, alt_allele) = (cols[3].as_bytes().to_vec(), alt_str.as_bytes().to_vec());
        let (end_0b, sv_len) = resolve_sv_bounds(pos_0b, &ref_allele, &alt_allele, &info);
        let variant_id = if cols[2].is_empty() || cols[2] == "." || alts.len() > 1 {
            format!("{}:{pos_1b}:{}:{alt_str}", cols[0], cols[3])
        } else {
            cols[2].to_owned()
        };
        out.push(CisVariantCandidate {
            chrom_id,
            pos_0b,
            end_0b,
            variant_id,
            ref_allele,
            alt_allele,
            sv_type: info.sv_type,
            sv_len,
            af,
            carriers,
        });
    }
}

/// `(end of the reference interval, length change)`; `POS` of a symbolic allele is the base before it.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    reason = "allele lengths << 2Gbp"
)]
fn resolve_sv_bounds(
    pos_0b: u32,
    ref_bytes: &[u8],
    alt_bytes: &[u8],
    info: &VcfInfoFields,
) -> (u32, i32) {
    let after = pos_0b.saturating_add(1);
    let ref_end = pos_0b.saturating_add(ref_bytes.len().max(1) as u32);
    let end_0b = match (info.sv_type, info.end_1b, info.sv_len) {
        (ty, Some(end), _) if ty != SvType::Ins => end.max(after),
        (SvType::Del | SvType::Dup | SvType::Inv, None, Some(len)) => {
            after.saturating_add(len.unsigned_abs())
        }
        _ => ref_end,
    };
    let sv_len = info.sv_len.unwrap_or_else(|| {
        let span = end_0b.saturating_sub(after) as i32;
        match info.sv_type {
            _ if !alt_bytes.starts_with(b"<") => alt_bytes.len() as i32 - ref_bytes.len() as i32,
            SvType::Del => -span,
            SvType::Dup | SvType::Inv => span,
            SvType::Ins | SvType::None => 0,
        }
    });
    (end_0b, sv_len)
}

/// Stream a cohort VCF or `.vcf.gz` file and extract rare cis-variants and SVs (`af <= max_af`).
///
/// Library-only: the input of `pulsar_core::causal_splice`, not used by any `pulsar` command.
///
/// # Errors
/// Returns [`IoError`] if the VCF file cannot be opened or read.
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap required by workspace API"
)]
pub fn read_cohort_cis_variants(
    path: &Path,
    chrom_lookup: &FxHashMap<String, u8>,
    sample_names: &[String],
    max_af: f64,
) -> Result<Vec<CisVariantCandidate>, IoError> {
    let mut reader = open_maybe_gzip(path)?;
    let (mut line, mut sample_map, mut out) =
        (String::with_capacity(1_024), Vec::new(), Vec::new());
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
        if trimmed.starts_with("#CHROM") {
            sample_map = map_vcf_samples(trimmed, sample_names);
        } else if !trimmed.is_empty() && !trimmed.starts_with('#') {
            parse_cohort_cis_row(trimmed, chrom_lookup, &sample_map, max_af, &mut out);
        }
    }
    out.sort_by(|a, b| {
        (a.chrom_id, a.pos_0b, a.end_0b, &a.variant_id).cmp(&(
            b.chrom_id,
            b.pos_0b,
            b.end_0b,
            &b.variant_id,
        ))
    });
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_cohort_cis_snvs_multiallelic_and_structural_variants() {
        let lookup: FxHashMap<String, u8> = [("chr10".into(), 0), ("chr2".into(), 1)]
            .into_iter()
            .collect();
        let samples = vec!["HG001".into(), "HG002".into(), "HG003".into()];
        let sample_map = map_vcf_samples(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001\tHG002\tHG003",
            &samples,
        );
        let mut out = Vec::new();
        for row in [
            "chr10\t89222511\trs116928232\tC\tT,G\t100\tPASS\tAC=2,1;AN=1188;AF=0.00168,0.00084\tGT\t0|1\t1|0\t0|2",
            "2\t230491501\tHGSV_39185\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;SVLEN=-3136;AF=0.00168\tGT\t0/0\t0/0\t1/1",
        ] {
            parse_cohort_cis_row(row, &lookup, &sample_map, 0.01, &mut out);
        }
        assert_eq!(
            (out.len(), &out[0].carriers[..], &out[1].carriers[..]),
            (3, &[(0, 1), (1, 1)][..], &[(2, 1)][..])
        );
        assert_eq!(
            (out[2].sv_type, out[2].end_0b, out[2].carriers[0]),
            (SvType::Del, 230_494_637, (2, 2))
        );
    }
}
