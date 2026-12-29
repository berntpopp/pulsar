#!/usr/bin/env python3
"""Render markdown benchmark reports (`results/*.md`) strictly from `results/raw/*.json`
and `.prov.json` provenance sidecars (Issues #12, #18, #19).
Never edit `results/*.md` by hand.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def verdict_of(data: dict, prov: dict) -> str:
    """Gate verdict of one result, from its own JSON and sidecar only (never from an older `.md`).

    Fails closed: only a literal `true` gate of a full-scale run on a clean tree is a PASS.
    """
    gate = data.get("gate_passed", data.get("pass"))
    if gate is False:
        return "FAIL"
    if gate is not True:
        return "UNKNOWN"
    if data.get("scale", "Full") != "Full":
        return "UNVERIFIED (quick run)"
    if prov.get("pulsar", {}).get("git_dirty", False):
        return "UNVERIFIED (dirty tree)"
    return "PASS"


def md_git_sha(md_file: Path) -> str | None:
    """`Git SHA` recorded in a rendered result page, or None."""
    if not md_file.exists():
        return None
    m = re.search(r"^- \*\*Git SHA:\*\* `([^`]+)`", md_file.read_text(encoding="utf-8"), re.M)
    return m.group(1) if m else None


def render_b_suite_md(stem: str, data: dict, prov: dict, out_dir: Path) -> None:
    pulsar_meta = prov.get("pulsar", {})
    git_sha = pulsar_meta.get("git_sha", data.get("git_sha", "unknown"))
    bin_sha = pulsar_meta.get("binary_sha256", "n/a")
    host = prov.get("host", {}).get("hostname", "n/a")
    verdict = verdict_of(data, prov)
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
    verdict = verdict_of(data, prov)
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
        f"- **Hash Table:** `{data.get('total_seeds')}` syncmer seeds (`{data.get('primary_buckets')}` buckets, `{data.get('hash_records')}` dense records)",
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
    n_header = len(index_lines)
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
        md_file = out_dir / f"{raw_json.stem}.md"
        verdict = verdict_of(data, prov)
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
        elif md_git_sha(md_file) != git_sha:
            # The page belongs to another run; its numbers and verdict must not stand beside this one.
            if raw_json.stem == "H9_large_scale_cohorts":
                render_h9_md(data, prov, out_dir)
            else:
                print(f"[STALE] {md_file} is not from {git_sha}: re-run its suite to refresh it", file=sys.stderr)

    if len(index_lines) == n_header:
        raise SystemExit(f"no B*/H* result JSON in {raw_dir}: SUMMARY.md left unchanged")
    summary_md = out_dir / "SUMMARY.md"
    summary_md.write_text("\n".join(index_lines) + "\n", encoding="utf-8")
    print(f"[RENDER] Wrote {summary_md}")


def selftest() -> int:
    """Offline: missing, false, quick and dirty gates never render as PASS, whatever an older page says."""
    old_md = "# x\n\n- **Gate Verdict:** `PASS`\n- **Git SHA:** `oldsha`\n"
    cases = [
        ({"gate_passed": True}, False, "PASS"),
        ({"gate_passed": False}, False, "FAIL"),
        ({"pass": False}, False, "FAIL"),
        ({"exact_hit_parity": True}, False, "UNKNOWN"),
        ({"gate_passed": "false"}, False, "UNKNOWN"),
        ({"gate_passed": True, "scale": "Quick"}, False, "UNVERIFIED (quick run)"),
        ({"gate_passed": True}, True, "UNVERIFIED (dirty tree)"),
    ]
    with tempfile.TemporaryDirectory(prefix="pulsar-render-results-") as tmp:
        for i, (data, dirty, want) in enumerate(cases):
            for stem in ("H2_mlp_graph_traversal", "B1_short_read_truth", "H9_large_scale_cohorts"):
                out = Path(tmp) / f"{i}_{stem}"
                (out / "raw").mkdir(parents=True)
                (out / f"{stem}.md").write_text(old_md)
                raw = out / "raw" / f"{stem}.json"
                raw.write_text(json.dumps(data))
                raw.with_name(raw.name + ".prov.json").write_text(
                    json.dumps({"pulsar": {"git_sha": "newsha", "git_dirty": dirty}})
                )
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    render_all(out / "raw", out)
                row = (out / "SUMMARY.md").read_text().splitlines()[-1]
                assert f"| **{want}** | `newsha` |" in row, (data, row)
                if not stem.startswith("H2"):
                    assert f"`{want}`" in (out / f"{stem}.md").read_text(), (data, stem)
        try:
            render_all(Path(tmp) / "absent", Path(tmp) / "none")
        except SystemExit:
            pass
        else:
            raise AssertionError("an empty raw directory must not overwrite SUMMARY.md")
    print("render_results.py --selftest: PASS")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "results" / "raw")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--selftest", action="store_true", help="Run the offline selftest")
    args = parser.parse_args()
    if args.selftest:
        return selftest()
    render_all(args.raw_dir, args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
