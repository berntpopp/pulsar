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

LEGACY_V012_SHA = "f34e0e08808f"
CURRENT_RELEASE_SHAS = frozenset({"65784e3"})

HISTORICAL_V012_BANNER = (
    "> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) "
    "and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release."
)

SUITE_TABLE_HEADER = [
    "| Suite / Hypothesis | Gate Verdict | Git SHA | Dirty Tree | Binary SHA-256 | Config SHA-256 | Host / Node |",
    "|---|---|---|---|---|---|---|",
]

CURRENT_RELEASE_LINES = [
    "Full tables, comparator metrics (`STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302 + bcftools 1.21 + whatshap`, `R OUTRIDER 1.28.1`), methodological notes, and known limits are recorded in [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md).",
    "",
    "| Gate / Benchmark | Commit | Verified Verdict & Key Numbers (`-C cascadelake`, 16T) |",
    "|---|---|---|",
    "| **CI, Golden Gate & `%zmm` Check** | `65784e3` | **PASS** — `869` passed, `0` failed, `3` ignored (29 suites, `PULSAR_REQUIRE_DATA=1`), `check.sh fmt lint loc selftest doctest docs meta` PASS, `NON_EVAL_ZMM = 0`, `63/63` golden gate PASS (`1T == 4T`, `manifest.tsv` SHA-256 `7aac74967b19...`; `0` SR keys changed and `12` LR keys refreshed in final pass) |",
    "| **Full-Depth Real Human `GIAB HG002` & Held-Out `HG001`** | `65784e3` | **PASS (with documented recall & ONT dRNA limits)** — Kinnex `5.00M`: `11m14s` / `12.44 GiB` (`8.8×` faster vs `mm2+bcf+wh`), `DP >= 15` SNP F1 `0.904` (`96.6%` prec / `84.8%` rec), INDEL F1 `0.583`, `0.03%` switch error (`24,168` pairs, `8` sw); PE `107.4M`: `34m53s` / `12.53 GiB` (`3.3×` faster & `2.5×` less RAM vs `STAR+bcf`), `DP >= 8` SNP F1 `0.621`; ONT dRNA `7.01M`: `9m27s` / `12.53 GiB` (`4.7×` faster), `-98.5%` indel FPs (`20,839 -> 314`; scored against the wrong truth, see [`giab_ont_labels.md`](giab_ont_labels.md)); held-out `HG001` dRNA `150k`: `-97.5%` indel FPs (`3,389 -> 86`), SNP prec `0.404` (`DP >= 4`) / `0.503` (`DP >= 15`) vs `0.261` `mm2+bcf` |",
    "| **Simulated Truth ([`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) `v0.2.8`)** | `65784e3` | **PASS** — `matched_40k` `jx_f1_0bp`: `sr` `0.8944`, `ont-cdna` `0.5342`, `ont-drna` `0.8176` (`indel_f1 0.6667`), `hifi` `0.6933` (`snp_f1 0.7727`, `asj_f1 0.9779`, `hp_flank_snp_f1 0.4444`); all 7 adversarial stress scenarios PASS (paralog fusion `1/1` `P=1.0, R=1.0`, ONT cDNA blind SNP F1 `0.9091`); simulated 40-sample `SMN1`/`SMN2` cohort `6/6` cases Rank 1–2 (`0` control FPs) |",
    "| **Scale, Thread Bounds & Cohort Screens** | `65784e3` | **PASS** — 10M simulated GRCh38 PE + VCF: `-9.1%` user CPU, `max_threads = 21`, `10.67 GiB` RSS, `16T == 3T` exact & 8/8 outputs byte-identical; 100-sample `splice-screen` `1:11.85` (byte-identical to `v0.25.0`), `--gtf` `1:22.36` (`1,068` gene calls, `16T == 3T` exact); 100-sample `outrider` `7.95 s` / `1.23 GiB` (`51.7×` faster than R `OUTRIDER`, call sets `1,026` vs `718`) |",
]

HISTORICAL_NOTES = [
    "### Corrections & provenance notes (historical `v0.12.0` runs; raw JSONs are gitignored)",
    "",
    "- **[1] H7:** the `v0.12.0` run's junction F1, `34.80 %` exact and `38.58 %` at ±10 bp, misses the registered `>= 70 %` /",
    "  `>= 80 %` (`experiments/HYPOTHESES.md`). It was printed as PASS in `v0.12.0` because the code tested ±10 bp F1 `>= 30 %`.",
    "  Latest measurement: `0.5511` / `0.6314` vs `0.70` / `0.80` ([`v0.23.2_opus_workstreams.md`](v0.23.2_opus_workstreams.md)), also a **FAIL**.",
    "- **[2] H9 and B4 (`GIAB HG002` SNP precision, registered `>= 80 %`):** `20` TP / `4` FP = `83.33 %` at `f34e0e08808f`;",
    "  `20 / 8` = `0.714` at `16d49f9` ([`H9A_phasing_issues.md`](H9A_phasing_issues.md)); `32 / 10` = `0.762` at `f87e8b0`",
    "  ([`H9A_issue346.md`](H9A_issue346.md)), `gate_passed = false` in [`v0.19.1`](v0.19.1_integration.md), unchanged in",
    "  [`v0.20`](v0.20_integration.md). `B4` scores the same calls and was not re-run on its own. One of the three pooled ONT files",
    "  held HG004 reads, so all of these counts are off ([`giab_ont_labels.md`](giab_ont_labels.md)).",
    "- **H4** compares pulsar's streamed counts with a brute-force recount of the same BAMs, not with FRASER output.",
    "  **H8** checks internal consistency only; no external truth was scored.",
]


def is_current_release(git_sha: str, git_dirty: bool, current_shas: frozenset[str]) -> bool:
    """Only clean runs matching the current-release SHA allow-list belong in Current release."""
    if git_dirty or not git_sha or git_sha == "unknown":
        return False
    return any(git_sha == s or git_sha.startswith(s) for s in current_shas)


def historical_banner_for(git_sha: str, git_dirty: bool, current_shas: frozenset[str]) -> str | None:
    """Return the one-line status banner for historical pages so re-rendering is idempotent."""
    if is_current_release(git_sha, git_dirty, current_shas):
        return None
    if git_sha == LEGACY_V012_SHA or git_sha.startswith(LEGACY_V012_SHA):
        return HISTORICAL_V012_BANNER
    return (
        f"> **Status:** `historical ({git_sha})` — see [`SUMMARY.md`](SUMMARY.md) "
        "and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release."
    )


def format_verdict_cell(hid: str, verdict: str, git_sha: str, historical: bool) -> str:
    """Format the Gate Verdict table cell; never mask historical H7 FAIL."""
    if historical:
        if hid == "H7_long_read_rnaseq":
            return "**FAIL** [1]"
        if (
            hid in ("B4_variants_phasing_ase_asj", "H9_large_scale_cohorts")
            and (git_sha == LEGACY_V012_SHA or git_sha.startswith(LEGACY_V012_SHA))
            and verdict == "PASS"
        ):
            return "**PASS**, later **FAIL** [2]"
    return f"**{verdict}**"


def md_verdict(md_file: Path) -> str:
    """Extract the base `Gate Verdict` token from a rendered result page, or UNKNOWN."""
    if not md_file.exists():
        return "UNKNOWN"
    m = re.search(r"^- \*\*Gate Verdict:\*\* `([^`]+)`", md_file.read_text(encoding="utf-8"), re.M)
    return m.group(1) if m else "UNKNOWN"


def rows_from_ro_crate(
    out_dir: Path, current_shas: frozenset[str] = CURRENT_RELEASE_SHAS
) -> tuple[dict[str, str], dict[str, str]]:
    """Read suite rows from `ro-crate-metadata.json`, keyed by `hid`."""
    crate_path = out_dir / "ro-crate-metadata.json"
    if not crate_path.exists():
        return {}, {}
    crate = json.loads(crate_path.read_text(encoding="utf-8"))
    current_rows: dict[str, str] = {}
    historical_rows: dict[str, str] = {}
    actions = [x for x in crate.get("@graph", []) if x.get("@type") == "CreateAction"]
    parsed: list[tuple[str, dict]] = []
    for action in actions:
        m = re.search(r"\(([^)]+)\)$", str(action.get("name", "")))
        if not m:
            continue
        hid = m.group(1)
        if not (hid.startswith("B") or hid.startswith("H")):
            continue
        parsed.append((hid, action))
    for hid, action in sorted(parsed, key=lambda pair: pair[0]):
        inst = action.get("instrument", {})
        git_sha = str(inst.get("git_sha", "unknown"))
        git_dirty = bool(inst.get("git_dirty", False))
        bin_sha = str(inst.get("binary_sha256", "n/a"))[:12]
        cfg_sha = str(action.get("config_sha256", "n/a"))[:12]
        host = str(action.get("host", {}).get("hostname", "n/a"))
        historical = not is_current_release(git_sha, git_dirty, current_shas)
        verdict = md_verdict(out_dir / f"{hid}.md")
        verdict_cell = format_verdict_cell(hid, verdict, git_sha, historical)
        row = f"| `{hid}` | {verdict_cell} | `{git_sha}` | `{git_dirty}` | `{bin_sha}` | `{cfg_sha}` | `{host}` |"
        if historical:
            historical_rows[hid] = row
        else:
            current_rows[hid] = row
    return current_rows, historical_rows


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


def render_b_suite_md(
    stem: str,
    data: dict,
    prov: dict,
    out_dir: Path,
    current_shas: frozenset[str] = CURRENT_RELEASE_SHAS,
) -> None:
    pulsar_meta = prov.get("pulsar", {})
    git_sha = str(pulsar_meta.get("git_sha", data.get("git_sha", "unknown")))
    git_dirty = bool(pulsar_meta.get("git_dirty", False))
    bin_sha = pulsar_meta.get("binary_sha256", "n/a")
    host = prov.get("host", {}).get("hostname", "n/a")
    verdict = verdict_of(data, prov)
    banner = historical_banner_for(git_sha, git_dirty, current_shas)
    lines = [
        f"# {stem} — Cluster Benchmark Report",
        "",
    ]
    if banner is not None:
        lines.extend([banner, ""])
    lines.extend([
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
    ])
    out_md = out_dir / f"{stem}.md"
    out_md.write_text("\n".join(lines), encoding="utf-8")


def render_h9_md(
    data: dict,
    prov: dict,
    out_dir: Path,
    current_shas: frozenset[str] = CURRENT_RELEASE_SHAS,
) -> None:
    pulsar_meta = prov.get("pulsar", {})
    git_sha = str(pulsar_meta.get("git_sha", data.get("git_sha", "unknown")))
    git_dirty = bool(pulsar_meta.get("git_dirty", False))
    host = prov.get("host", {}).get("hostname", data.get("hostname", "unknown"))
    gt = data.get("hg002_truth", {})
    verdict = verdict_of(data, prov)
    n_sg = len(data.get("sgnex_samples", []))
    n_pe = len(data.get("pe_samples", []))
    n_tot = 1 + n_sg + n_pe
    banner = historical_banner_for(git_sha, git_dirty, current_shas)

    lines = [
        f"# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K` Transcripts) & {n_tot}-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis` + `MAGE`)",
        "",
    ]
    if banner is not None:
        lines.extend([banner, ""])
    lines.extend([
        f"- **Gate Verdict:** `{verdict}`",
        "- **Scale:** `Full` (SLURM `--exclusive`, 32 threads)",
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
    ])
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


def render_all(
    raw_dir: Path,
    out_dir: Path,
    current_shas: frozenset[str] = CURRENT_RELEASE_SHAS,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    current_by_hid: dict[str, str] = {}
    historical_by_hid: dict[str, str] = {}

    raw_jsons = sorted(raw_dir.glob("*.json")) if raw_dir.exists() else []
    for raw_json in raw_jsons:
        if raw_json.name.endswith(".prov.json"):
            continue
        if not (raw_json.name.startswith("B") or raw_json.name.startswith("H")):
            continue
        if raw_json.name.startswith("HG002_"):
            continue
        data = json.loads(raw_json.read_text(encoding="utf-8"))
        prov_path = raw_json.with_name(raw_json.name + ".prov.json")
        prov = json.loads(prov_path.read_text(encoding="utf-8")) if prov_path.exists() else {}
        hid = str(data.get("hypothesis_id", raw_json.stem))
        md_file = out_dir / f"{raw_json.stem}.md"
        verdict = verdict_of(data, prov)
        pulsar_meta = prov.get("pulsar", {})
        git_sha = str(pulsar_meta.get("git_sha", data.get("git_sha", "unknown")))
        git_dirty = bool(pulsar_meta.get("git_dirty", False))
        bin_sha = str(pulsar_meta.get("binary_sha256", "n/a"))[:12]
        cfg_sha = str(prov.get("config_sha256", "n/a"))[:12]
        host = str(prov.get("host", {}).get("hostname", "n/a"))
        historical = not is_current_release(git_sha, git_dirty, current_shas)
        verdict_cell = format_verdict_cell(hid, verdict, git_sha, historical)
        row = f"| `{hid}` | {verdict_cell} | `{git_sha}` | `{git_dirty}` | `{bin_sha}` | `{cfg_sha}` | `{host}` |"
        if historical:
            historical_by_hid[hid] = row
        else:
            current_by_hid[hid] = row
        if raw_json.stem.startswith("B"):
            render_b_suite_md(raw_json.stem, data, prov, out_dir, current_shas)
        elif md_git_sha(md_file) != git_sha:
            # The page belongs to another run; its numbers and verdict must not stand beside this one.
            if raw_json.stem == "H9_large_scale_cohorts":
                render_h9_md(data, prov, out_dir, current_shas)
            else:
                print(f"[STALE] {md_file} is not from {git_sha}: re-run its suite to refresh it", file=sys.stderr)

    # Always backfill missing historical rows (including H7 FAIL [1]) by `hid` from
    # `ro-crate-metadata.json` even when `results/raw/` is non-empty.
    crate_current, crate_historical = rows_from_ro_crate(out_dir, current_shas)
    for hid, row in crate_current.items():
        current_by_hid.setdefault(hid, row)
    for hid, row in crate_historical.items():
        historical_by_hid.setdefault(hid, row)

    if not current_by_hid and not historical_by_hid:
        raise SystemExit(f"no B*/H* result JSON in {raw_dir}: SUMMARY.md left unchanged")

    current_rows = [row for _, row in sorted(current_by_hid.items())]
    historical_rows = [row for _, row in sorted(historical_by_hid.items())]

    index_lines = [
        "# pulsar — Generated Benchmark Results Summary",
        "",
        "> Generated automatically by `python3 scripts/render_results.py` from `results/raw/*.json` and `.prov.json` (with historical `v0.12.0` rows backfilled from `results/ro-crate-metadata.json`). Never hand-edit.",
        "",
        "## Current release (`v0.26.0`, `65784e3`) — Intel Xeon Cascade Lake Verification Summary",
        "",
        *CURRENT_RELEASE_LINES,
    ]

    if current_rows:
        index_lines.extend([
            "",
            "### Current-release suite runs",
            "",
            *SUITE_TABLE_HEADER,
            *current_rows,
        ])

    index_lines.extend([
        "",
        "## Historical (`v0.12.0`, `f34e0e08808f`)",
        "",
    ])
    if historical_rows:
        index_lines.extend([
            "> Archived `v0.12.0` (`f34e0e08808f`) and non-current-release suite runs; paths are kept stable for provenance links.",
            "",
            *SUITE_TABLE_HEADER,
            *historical_rows,
            "",
            *HISTORICAL_NOTES,
        ])
    else:
        index_lines.append("_No historical (`v0.12.0`) raw records were present in this render directory._")

    summary_md = out_dir / "SUMMARY.md"
    summary_md.write_text("\n".join(index_lines) + "\n", encoding="utf-8")
    print(f"[RENDER] Wrote {summary_md}")


def selftest() -> int:
    """Offline: missing, false, quick and dirty gates never render as PASS; Current release precedes Historical; stale/dirty SHAs stay Historical; H7 FAIL is backfilled and never masked."""
    old_md = "# x\n\n- **Gate Verdict:** `PASS`\n- **Git SHA:** `oldsha`\n"
    test_current = frozenset({"newsha"})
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
                    render_all(out / "raw", out, current_shas=test_current)
                summary = (out / "SUMMARY.md").read_text()
                cur_idx = summary.index("## Current release")
                hist_idx = summary.index("## Historical")
                assert cur_idx < hist_idx, "Current release section must precede Historical"
                row_pat = f"| **{want}** | `newsha` |"
                if dirty:
                    assert row_pat not in summary[cur_idx:hist_idx], (data, summary)
                    assert row_pat in summary[hist_idx:], (data, summary)
                else:
                    assert row_pat in summary[cur_idx:hist_idx], (data, summary)
                if not stem.startswith("H2"):
                    assert f"`{want}`" in (out / f"{stem}.md").read_text(), (data, stem)

        # Partial results/raw/ + stale SHA + idempotent banners + backfill of H7 FAIL [1].
        partial = Path(tmp) / "partial"
        (partial / "raw").mkdir(parents=True)
        (partial / "H7_long_read_rnaseq.md").write_text(old_md)
        (partial / "B1_short_read_truth.md").write_text(old_md)
        (partial / "ro-crate-metadata.json").write_text(
            json.dumps({
                "@graph": [
                    {
                        "@id": "#run-B1_short_read_truth-1",
                        "@type": "CreateAction",
                        "name": "pulsar execution (B1_short_read_truth)",
                        "instrument": {
                            "git_sha": LEGACY_V012_SHA,
                            "git_dirty": False,
                            "binary_sha256": "f13b331834880000",
                        },
                        "config_sha256": "efda98e987f60000",
                        "host": {"hostname": "hpc-node"},
                    },
                    {
                        "@id": "#run-H7_long_read_rnaseq-1",
                        "@type": "CreateAction",
                        "name": "pulsar execution (H7_long_read_rnaseq)",
                        "instrument": {
                            "git_sha": LEGACY_V012_SHA,
                            "git_dirty": False,
                            "binary_sha256": "acce6a97abab0000",
                        },
                        "config_sha256": "c50a662a1b9d0000",
                        "host": {"hostname": "megalodon"},
                    },
                ]
            })
        )
        # Clean allow-listed current-release run -> Current release
        (partial / "raw" / "H2_mlp_graph_traversal.json").write_text(json.dumps({"gate_passed": True}))
        (partial / "raw" / "H2_mlp_graph_traversal.json.prov.json").write_text(
            json.dumps({"pulsar": {"git_sha": "newsha", "git_dirty": False}})
        )
        # Stale clean SHA (not in allow-list) -> must stay Historical, never Current release
        (partial / "raw" / "H3_avx512_abridged_realign.json").write_text(json.dumps({"gate_passed": True}))
        (partial / "raw" / "H3_avx512_abridged_realign.json.prov.json").write_text(
            json.dumps({"pulsar": {"git_sha": "deadbeef0001", "git_dirty": False}})
        )
        # Historical B2 + H9 runs -> Historical + idempotent v0.12.0 banner in rendered .md
        (partial / "raw" / "B2_long_read_truth_and_sgnex.json").write_text(json.dumps({"gate_passed": True}))
        (partial / "raw" / "B2_long_read_truth_and_sgnex.json.prov.json").write_text(
            json.dumps({"pulsar": {"git_sha": LEGACY_V012_SHA, "git_dirty": False}})
        )
        (partial / "raw" / "H9_large_scale_cohorts.json").write_text(json.dumps({"gate_passed": True}))
        (partial / "raw" / "H9_large_scale_cohorts.json.prov.json").write_text(
            json.dumps({"pulsar": {"git_sha": LEGACY_V012_SHA, "git_dirty": False}})
        )
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            render_all(partial / "raw", partial, current_shas=test_current)
        partial_summary = (partial / "SUMMARY.md").read_text()
        cur_idx = partial_summary.index("## Current release")
        hist_idx = partial_summary.index("## Historical")
        assert cur_idx < hist_idx
        assert "| `H2_mlp_graph_traversal` | **PASS** | `newsha` |" in partial_summary[cur_idx:hist_idx]
        assert "deadbeef0001" not in partial_summary[cur_idx:hist_idx]
        assert "| `H3_avx512_abridged_realign` | **PASS** | `deadbeef0001` |" in partial_summary[hist_idx:]
        assert "| `B1_short_read_truth` | **PASS** | `f34e0e08808f` |" in partial_summary[hist_idx:]
        assert "| `H7_long_read_rnaseq` | **FAIL** [1] | `f34e0e08808f` |" in partial_summary[hist_idx:]
        assert "| `H9_large_scale_cohorts` | **PASS**, later **FAIL** [2] | `f34e0e08808f` |" in partial_summary[hist_idx:]
        assert "0.5511" in partial_summary and "0.6314" in partial_summary
        assert HISTORICAL_V012_BANNER in (partial / "B2_long_read_truth_and_sgnex.md").read_text()
        assert HISTORICAL_V012_BANNER in (partial / "H9_large_scale_cohorts.md").read_text()

        # Fallback from ro-crate-metadata.json when raw/ is absent.
        crate_dir = Path(tmp) / "crate_only"
        crate_dir.mkdir(parents=True)
        (crate_dir / "H7_long_read_rnaseq.md").write_text(old_md)
        (crate_dir / "ro-crate-metadata.json").write_text(
            json.dumps({
                "@graph": [
                    {
                        "@id": "#run-H7_long_read_rnaseq-1",
                        "@type": "CreateAction",
                        "name": "pulsar execution (H7_long_read_rnaseq)",
                        "instrument": {
                            "git_sha": LEGACY_V012_SHA,
                            "git_dirty": False,
                            "binary_sha256": "acce6a97abab0000",
                        },
                        "config_sha256": "c50a662a1b9d0000",
                        "host": {"hostname": "megalodon"},
                    }
                ]
            })
        )
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            render_all(crate_dir / "raw", crate_dir, current_shas=test_current)
        crate_summary = (crate_dir / "SUMMARY.md").read_text()
        assert crate_summary.index("## Current release") < crate_summary.index("## Historical")
        assert "| `H7_long_read_rnaseq` | **FAIL** [1] | `f34e0e08808f` |" in crate_summary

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
    parser.add_argument(
        "--current-sha",
        action="append",
        default=None,
        help="Allow-listed clean git SHA for Current release (repeatable; defaults to current release SHA)",
    )
    parser.add_argument("--selftest", action="store_true", help="Run the offline selftest")
    args = parser.parse_args()
    if args.selftest:
        return selftest()
    current_shas = frozenset(args.current_sha) if args.current_sha else CURRENT_RELEASE_SHAS
    render_all(args.raw_dir, args.out_dir, current_shas=current_shas)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
