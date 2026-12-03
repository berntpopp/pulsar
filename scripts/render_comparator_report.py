#!/usr/bin/env python3
"""Render standardized PULSAR comparator benchmark reports and figures (#385).

Consumes JSON produced by `scripts/cluster/bench_comparators.py` and writes:
  1. Markdown summary table (`docs/benchmarks/current-release.md`), and
  2. Optional multi-panel comparison figure (`docs/assets/comparison.png` when
     `matplotlib` is available, or deterministic SVG fallback).

Usage:
  python3 scripts/render_comparator_report.py --selftest
  python3 scripts/render_comparator_report.py --in report.json --out-md docs/benchmarks/current-release.md [--out-fig docs/assets/comparison.png]
"""

from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path
from typing import Any


def format_accuracy(acc: dict[str, Any]) -> str:
    if not acc:
        return "-"
    parts = []
    for k in sorted(acc):
        v = acc[k]
        if isinstance(v, float):
            parts.append(f"{k}={v:.4f}")
        else:
            parts.append(f"{k}={v}")
    return ", ".join(parts)


def render_markdown(report: dict[str, Any], title: str = "PULSAR Comparator Benchmark Report") -> str:
    runs = report.get("runs", [])
    lines = [
        f"# {title}",
        "",
        f"Schema version: `{report.get('schema_version', '1.0')}` | Runs: `{len(runs)}`",
        "",
        "| Domain | Dataset | Tool | Version | Threads | Wall (s) | CPU (s) | Max RSS (MiB) | Disk (MiB) | Reads/s | Accuracy |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in runs:
        s = r["sizing"]
        acc_str = format_accuracy(r.get("accuracy", {}))
        lines.append(
            f"| {r.get('domain', '-')} | `{s['dataset']}` | **{s['tool']}** | `{s['tool_version']}` "
            f"| {s['threads']} | {s['wall_s']:.2f} | {s['cpu_s']:.2f} | {s['max_rss_mib']:.1f} "
            f"| {s['work_disk_mib']:.1f} | {s['reads_per_s']:.1f} | {acc_str} |"
        )
    if runs:
        s0 = runs[0]["sizing"]
        lines.extend(
            [
                "",
                "## Provenance",
                f"- Git SHA: `{s0.get('git_sha', 'unknown')}`",
                f"- CPU model: `{s0.get('cpu_model', 'unknown')}`",
                f"- Seed: `{s0.get('seed', 42)}`",
            ]
        )
    return "\n".join(lines) + "\n"


def render_svg_bar_chart(runs: list[dict[str, Any]], out_path: Path) -> None:
    """Zero-dependency deterministic SVG fallback when matplotlib is unavailable."""
    w, h = 760, 60 + 44 * max(len(runs), 1)
    max_wall = max((float(r["sizing"]["wall_s"]) for r in runs), default=1.0) or 1.0
    max_rss = max((float(r["sizing"]["max_rss_mib"]) for r in runs), default=1.0) or 1.0
    elems = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="16" y="28" font-family="monospace" font-size="15" font-weight="bold">PULSAR Comparator Benchmark (Wall s / Max RSS MiB)</text>',
    ]
    for i, r in enumerate(runs):
        s = r["sizing"]
        y = 50 + i * 44
        label = f"{s['tool']} ({s['dataset']})"
        bw_wall = int(200.0 * float(s["wall_s"]) / max_wall)
        bw_rss = int(200.0 * float(s["max_rss_mib"]) / max_rss)
        elems.append(f'<text x="16" y="{y + 14}" font-family="monospace" font-size="12">{label}</text>')
        elems.append(f'<rect x="240" y="{y}" width="{max(bw_wall, 2)}" height="14" fill="#2563eb"/>')
        elems.append(f'<text x="{246 + bw_wall}" y="{y + 12}" font-family="monospace" font-size="11">{s["wall_s"]:.2f}s</text>')
        elems.append(f'<rect x="240" y="{y + 18}" width="{max(bw_rss, 2)}" height="14" fill="#10b981"/>')
        elems.append(f'<text x="{246 + bw_rss}" y="{y + 30}" font-family="monospace" font-size="11">{s["max_rss_mib"]:.0f} MiB</text>')
    elems.append("</svg>\n")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(elems))


def render_figure(report: dict[str, Any], out_fig: Path) -> None:
    runs = report.get("runs", [])
    if out_fig.suffix.lower() == ".svg":
        render_svg_bar_chart(runs, out_fig)
        return
    try:
        import matplotlib  # type: ignore

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # type: ignore

        labels = [f"{r['sizing']['tool']}\n({r['sizing']['dataset']})" for r in runs]
        walls = [float(r["sizing"]["wall_s"]) for r in runs]
        rss = [float(r["sizing"]["max_rss_mib"]) / 1024.0 for r in runs]
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
        ax1.barh(labels, walls, color="#2563eb")
        ax1.set_xlabel("Wall time (s)")
        ax1.set_title("Runtime")
        ax2.barh(labels, rss, color="#10b981")
        ax2.set_xlabel("Peak RSS (GiB)")
        ax2.set_title("Memory")
        fig.tight_layout()
        out_fig.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_fig, dpi=150)
        plt.close(fig)
    except ImportError:
        svg_path = out_fig.with_suffix(".svg")
        render_svg_bar_chart(runs, svg_path)


def selftest() -> int:
    sample = {
        "schema_version": "1.0",
        "runs": [
            {
                "domain": "sr_alignment",
                "sizing": {
                    "dataset": "b7_sr_10m",
                    "tool": "PULSAR",
                    "tool_version": "0.24.0",
                    "cpu_model": "selftest-cpu",
                    "threads": 16,
                    "wall_s": 24.5,
                    "cpu_s": 210.0,
                    "max_rss_mib": 9150.0,
                    "work_disk_mib": 420.0,
                    "reads_per_s": 408163.3,
                    "exit_code": 0,
                    "git_sha": "deadbee",
                    "seed": 42,
                },
                "accuracy": {"mapping_f1": 0.991, "indel_f1": 0.933},
            },
            {
                "domain": "sr_alignment",
                "sizing": {
                    "dataset": "b7_sr_10m",
                    "tool": "STAR",
                    "tool_version": "2.7.11b",
                    "cpu_model": "selftest-cpu",
                    "threads": 16,
                    "wall_s": 28.0,
                    "cpu_s": 260.0,
                    "max_rss_mib": 31800.0,
                    "work_disk_mib": 510.0,
                    "reads_per_s": 357142.9,
                    "exit_code": 0,
                    "git_sha": "deadbee",
                    "seed": 42,
                },
                "accuracy": {"mapping_f1": 0.989},
            },
        ],
    }
    with tempfile.TemporaryDirectory(prefix="pulsar-render-selftest-") as tmp:
        md = render_markdown(sample)
        assert "| **PULSAR** |" in md and "| **STAR** |" in md
        assert "indel_f1=0.9330" in md
        svg_out = Path(tmp) / "comparison.svg"
        render_figure(sample, svg_out)
        assert svg_out.exists() and "<svg" in svg_out.read_text()
    print("render_comparator_report.py --selftest: PASS")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Render PULSAR comparator report")
    ap.add_argument("--in", dest="in_json", type=Path, help="Input report.json")
    ap.add_argument("--out-md", type=Path, help="Output Markdown path")
    ap.add_argument("--out-fig", type=Path, help="Optional output PNG/SVG figure path")
    ap.add_argument("--title", default="PULSAR Comparator Benchmark Report")
    ap.add_argument("--selftest", action="store_true", help="Run offline selftest")
    args = ap.parse_args()

    if args.selftest:
        return selftest()
    if not args.in_json or not args.out_md:
        ap.error("provide --in and --out-md (or --selftest)")

    report = json.loads(args.in_json.read_text())
    args.out_md.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.write_text(render_markdown(report, title=args.title))
    if args.out_fig:
        render_figure(report, args.out_fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
