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
        data = json.loads(raw_json.read_text(encoding="utf-8"))
        prov_path = raw_json.with_name(raw_json.name + ".prov.json")
        prov = json.loads(prov_path.read_text(encoding="utf-8")) if prov_path.exists() else {}
        hid = data.get("hypothesis_id", raw_json.stem)
        gate = data.get("gate_passed")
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
