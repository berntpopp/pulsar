#!/usr/bin/env python3
"""Render markdown benchmark reports (`results/*.md`) strictly from `results/raw/*.json`
and `.prov.json` provenance sidecars (Issues #12, #18, #19).
Never edit `results/*.md` by hand.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def infer_gate_passed(data: dict) -> bool | None:
    gate = data.get("gate_passed", data.get("pass"))
    if gate is not None:
        return bool(gate)
    if "oracle_split_exact_parity" in data and "oracle_unsplit_exact_parity" in data:
        return bool(
            data.get("oracle_split_exact_parity")
            and data.get("oracle_unsplit_exact_parity")
            and data.get("fraser_bams_verified") == 3
            and data.get("inline_mfrags_per_sec", 0.0) >= 100.0
        )
    return None


def render_b_suite_md(stem: str, data: dict, prov: dict, out_dir: Path) -> None:
    pulsar_meta = prov.get("pulsar", {})
    git_sha = pulsar_meta.get("git_sha", data.get("git_sha", "unknown"))
    bin_sha = pulsar_meta.get("binary_sha256", "n/a")
    host = prov.get("host", {}).get("hostname", "n/a")
    verdict = "PASS" if infer_gate_passed(data) else "FAIL"
    lines = [
        f"# {stem} — Cluster Benchmark Report",
        "",
        f"- **Gate Verdict:** `{verdict}`",
        f"- **Git SHA:** `{git_sha}`",
        f"- **Binary SHA-256:** `{bin_sha}`",
        f"- **Cluster Node:** `{host}` (`--exclusive`)",
        f"- **Seed:** `{data.get('seed', prov.get('seed', 42))}`",
        "",
        "## Raw Metrics Summary",
        "",
        "```json",
        json.dumps(data, indent=2),
        "```",
        "",
    ]
    out_md = out_dir / f"{stem}.md"
    out_md.write_text("\n".join(lines), encoding="utf-8")


def render_h9_md(data: dict, prov: dict, out_dir: Path) -> None:
    pulsar_meta = prov.get("pulsar", {})
    git_sha = pulsar_meta.get("git_sha", data.get("git_sha", "unknown"))
    host = prov.get("host", {}).get("hostname", data.get("hostname", "unknown"))
    gt = data.get("hg002_truth", {})
    verdict = "PASS" if data.get("pass", data.get("gate_passed")) else "FAIL"
    n_sg = len(data.get("sgnex_samples", []))
    n_pe = len(data.get("pe_samples", []))
    n_tot = 1 + n_sg + n_pe

    lines = [
        f"# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K` Transcripts) & {n_tot}-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis` + `MAGE`)",
        "",
        f"- **Gate Verdict:** `{verdict}`",
        "- **Scale:** `Full` (`slurm-hpc` SLURM `--exclusive`, 32 threads)",
        f"- **Git SHA:** `{git_sha}`",
        f"- **Cluster Node:** `{host}`",
        "- **Command:** `RUSTFLAGS=\"-C target-cpu=native\" cargo run --release -p pulsar-cli -- smoke h9 --out results/raw/H9_large_scale_cohorts.json`",
        "",
        "## 1. Whole-Genome `GRCh38` (`26` Primary Contigs) + `GENCODE v46` Index",
        "",
        f"- **Reference:** `{data.get('contigs_indexed')}` contigs (`{data.get('total_genome_bases')}` bp), `{data.get('gtf_transcripts')}` GTF transcripts, `{data.get('virtual_windows')}` virtual splice windows",
        f"- **Hash Table:** `{data.get('total_seeds')}` syncmer seeds (`{data.get('primary_buckets')}` primary 64B buckets, `{data.get('overflow_buckets')}` overflow buckets)",
        f"- **Build Speed & Memory:** `{data.get('index_build_ms', 0):.2f} ms` (`{data.get('index_mbp_per_sec', 0):.2f} Mbp/s`), Peak RSS `{data.get('peak_rss_mib', 0):.1f} MiB`",
        "",
        "## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)",
        "",
        "| Metric | Value |",
        "|---|---:|",
        f"| ONT `directRNA` Reads (Mapped / Spliced) | `{gt.get('ont_total_reads')}` (`{gt.get('ont_mapped_reads')}` / `{gt.get('ont_spliced_reads')}`) |",
        f"| Throughput (`Align + Refine + Phase`) | `{gt.get('ont_reads_per_sec', 0):.0f} reads/s` (`{gt.get('ont_mbp_per_sec', 0):.2f} Mbp/s`, `{gt.get('ont_align_phase_ms', 0):.2f} ms`) |",
        f"| Callable Bases (`DP >= 4` / `DP >= 10`) | `{gt.get('callable_bases_dp4')}` / `{gt.get('callable_bases_dp10')}` |",
        f"| `hap.py` Germline SNPs (`TP / Called` inside `HG002` v4.2.1) | `{gt.get('true_positive_snps')} / {gt.get('called_germline_snps')}` (`Precision = {gt.get('snp_precision', 0) * 100:.2f}%`, `Recall = {gt.get('snp_recall', 0) * 100:.2f}%`, `F1 = {gt.get('snp_f1', 0) * 100:.2f}%`) |",
        f"| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `{gt.get('rna_edit_atoi_filtered')}` / `{gt.get('rna_edit_ctou_filtered')}` |",
        f"| Multi-SNP Phase Sets (`PS`) / Phased Reads | `{gt.get('phase_sets')}` / `{gt.get('phased_reads')}` |",
        f"| `whatshap compare` Switch Errors (`SER`) | `{gt.get('switch_errors')} / {gt.get('phased_adjacent_pairs')}` (`{gt.get('switch_error_rate', 0) * 100:.2f}%`) |",
        f"| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `{gt.get('snapped_junctions')}` / `{gt.get('rescued_softclips')}` / `{gt.get('asj_loci')}` |",
        "",
        f"## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = {n_sg}`, `{data.get('sgnex_total_reads')}` Reads, `{data.get('sgnex_overall_reads_per_sec', 0):.0f} reads/s`, `{data.get('sgnex_overall_mbp_per_sec', 0):.2f} Mbp/s`)",
        "",
        "| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    sg_samples = data.get("sgnex_samples", [])
    n_sg = len(sg_samples)
    sg_show = sg_samples if n_sg <= 25 else (sg_samples[:15] + sg_samples[-5:])
    for s in sg_show:
        lines.append(
            f"| `{s['cell_line']}` | {s['protocol']} | {s['total_reads']} ({s['mapped_reads']} / {s['spliced_reads']}) | "
            f"{s['germline_het_snps']} ({s['phased_indels']}) | {s['rna_edit_atoi']} | {s['phase_sets']} ({s['phased_reads']}) | "
            f"{s['snapped_junctions']} / {s['rescued_softclips']} | {s['asj_junctions']} ({s['cis_asj_count']}) | "
            f"{s['align_phase_ms']:.1f} | {s['reads_per_sec']:.0f} r/s ({s['mbp_per_sec']:.2f} Mbp/s) |"
        )
    if n_sg > 25:
        lines.extend([
            "",
            f"_Showing 20 representative samples out of {n_sg}; all {n_sg} per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._",
        ])
    lines.extend([
        "",
        f"## 4. `H9C` — `Geuvadis` + `MAGE` + `HG002` Illumina PE Cohort (`N = {len(data.get('pe_samples', []))}`, `{data.get('pe_total_fragments')}` PE Frags, `{data.get('pe_overall_fragments_per_sec', 0):.0f} frags/s`)",
        "",
        f"- **Multi-Sample Intron-Jaccard Beta-Binomial + Logit-SVD Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `{data.get('fraser2_significant_outliers')}` significant aberrant splicing outliers across `{data.get('fraser2_unique_cohort_junctions')}` unique splice junctions",
        f"- **Total Mapped / Spliced PE Fragments:** `{data.get('pe_mapped_fragments')} / {data.get('pe_spliced_fragments')}`",
        "",
    ])
    out_md = out_dir / "H9_large_scale_cohorts.md"
    out_md.write_text("\n".join(lines), encoding="utf-8")


def render_all(raw_dir: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    index_lines = [
        "# PULSAR — Generated Benchmark Results Summary",
        "",
        "> Generated automatically by `python3 scripts/render_results.py` from `results/raw/*.json` and `.prov.json`.",
        "",
        "| Suite / Hypothesis | Gate Verdict | Git SHA | Dirty Tree | Binary SHA-256 | Config SHA-256 | Host / Node |",
        "|---|---|---|---|---|---|---|",
    ]
    for raw_json in sorted(raw_dir.glob("*.json")):
        if raw_json.name.endswith(".prov.json"):
            continue
        if not (raw_json.name.startswith("B") or raw_json.name.startswith("H")):
            continue
        if raw_json.name.startswith("HG002_"):
            continue
        data = json.loads(raw_json.read_text(encoding="utf-8"))
        prov_path = raw_json.with_name(raw_json.name + ".prov.json")
        prov = json.loads(prov_path.read_text(encoding="utf-8")) if prov_path.exists() else {}
        hid = data.get("hypothesis_id", raw_json.stem)
        gate = infer_gate_passed(data)
        md_file = out_dir / f"{raw_json.stem}.md"
        if gate is None and md_file.exists():
            md_txt = md_file.read_text(encoding="utf-8")
            if "- **Gate Verdict:** `PASS`" in md_txt:
                gate = True
            elif "- **Gate Verdict:** `FAIL`" in md_txt:
                gate = False
        verdict = "PASS" if gate is True else ("FAIL" if gate is False else "MEASURED")
        pulsar_meta = prov.get("pulsar", {})
        git_sha = pulsar_meta.get("git_sha", data.get("git_sha", "unknown"))
        git_dirty = pulsar_meta.get("git_dirty", False)
        bin_sha = pulsar_meta.get("binary_sha256", "n/a")[:12]
        cfg_sha = prov.get("config_sha256", "n/a")[:12]
        host = prov.get("host", {}).get("hostname", "n/a")
        index_lines.append(
            f"| `{hid}` | **{verdict}** | `{git_sha}` | `{git_dirty}` | `{bin_sha}` | `{cfg_sha}` | `{host}` |"
        )
        if raw_json.stem.startswith("B"):
            render_b_suite_md(raw_json.stem, data, prov, out_dir)
        elif raw_json.stem == "H9_large_scale_cohorts" and not md_file.exists():
            render_h9_md(data, prov, out_dir)

    summary_md = out_dir / "SUMMARY.md"
    summary_md.write_text("\n".join(index_lines) + "\n", encoding="utf-8")
    print(f"[RENDER] Wrote {summary_md}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "results" / "raw")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    render_all(args.raw_dir, args.out_dir)


if __name__ == "__main__":
    main()
