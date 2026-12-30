#!/usr/bin/env python3
"""Render the config-driven Benchmarks section of README.md from docs/benchmarks/benchmarks.toml.

Usage:
  python3 scripts/render_readme_benchmarks.py            # update README.md in place
  python3 scripts/render_readme_benchmarks.py --check    # fail if README.md is out of sync
  python3 scripts/render_readme_benchmarks.py --selftest # run offline unit checks
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
DEFAULT_CONFIG = ROOT / "docs" / "benchmarks" / "benchmarks.toml"
DEFAULT_README = ROOT / "README.md"
START_MARKER = "<!-- BENCHMARKS:START -->"
END_MARKER = "<!-- BENCHMARKS:END -->"


def render_benchmarks(cfg: dict) -> str:
    meta = cfg["meta"]
    lines: list[str] = [
        f"<!-- Generated from docs/benchmarks/benchmarks.toml by scripts/render_readme_benchmarks.py -->",
        "",
        f"Measured on {meta['human_dataset']} ({meta['release']}, {meta['hardware']}).",
        "",
        "### Speed and memory",
        "",
        "| Dataset | Pipeline | Total time | Peak RAM |",
        "|---|---|---:|---:|",
    ]
    for row in cfg["speed"]:
        lines.append(
            f"| {row['dataset']} | **pulsar** | **{row['pulsar_time']}** | **{row['pulsar_ram']}** |"
        )
        lines.append(
            f"| | `{row['comparator']}` | {row['comparator_time']} | {row['comparator_ram']} |"
        )

    lines += [
        "",
        cfg["speed_note"]["text"],
        "",
        "### SNP accuracy",
        "",
        "Precision / recall / F1 at sites with at least the given read depth (`DP`).",
        "",
        "| Dataset | Pipeline | `DP >= 4` | Higher depth |",
        "|---|---|---:|---:|",
    ]
    for row in cfg["snp_accuracy"]:
        lines.append(
            f"| {row['dataset']} | pulsar | {row['pulsar_dp4']} | {row['pulsar_hi']} |"
        )
        lines.append(
            f"| | `{row['comparator']}` | {row['comparator_dp4']} | {row['comparator_hi']} |"
        )

    lines += ["", cfg["snp_notes"]["intro"], ""]
    for bullet in cfg["snp_notes"]["bullets"]:
        lines.append(f"- {bullet}")

    lines += [
        "",
        f"### Splicing, expression outliers, fusions, and allele-specific analysis (simulated)",
        "",
        f"Evaluated on ground-truth cohorts from [`{meta['simulator']}`]({meta['simulator_url']}), a companion simulator and scorer by the same author.",
        "",
        "| Capability | Benchmark | Result |",
        "|---|---|---|",
    ]
    for row in cfg["simulated_capabilities"]:
        lines.append(f"| {row['capability']} | {row['benchmark']} | {row['result']} |")

    lines += [
        "",
        "See [`docs/benchmarks/benchmarks.toml`](docs/benchmarks/benchmarks.toml) for the structured data, the [full benchmark report](docs/benchmarks/current-release.md) for methods and tool versions, and the [results summary](results/SUMMARY.md) for earlier releases.",
    ]
    return "\n".join(lines) + "\n"


def splice_readme(readme_text: str, rendered: str) -> str:
    start = readme_text.find(START_MARKER)
    end = readme_text.find(END_MARKER)
    if start == -1 or end == -1 or end < start:
        raise SystemExit(f"ERROR: README missing {START_MARKER} ... {END_MARKER} markers")
    before = readme_text[: start + len(START_MARKER)]
    after = readme_text[end:]
    return f"{before}\n{rendered}{after}"


def selftest() -> None:
    sample = tomllib.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))
    out = render_benchmarks(sample)
    assert "### Speed and memory" in out
    assert "### SNP accuracy" in out
    assert "### Splicing, expression outliers, fusions, and allele-specific analysis (simulated)" in out
    dummy = f"# Title\n\n{START_MARKER}\nold\n{END_MARKER}\n\n## Next\n"
    updated = splice_readme(dummy, out)
    assert updated == splice_readme(updated, out), "splice_readme must be idempotent"
    assert "## Next" in updated and "old" not in updated
    print("render_readme_benchmarks.py --selftest: PASS")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=pathlib.Path, default=DEFAULT_CONFIG)
    parser.add_argument("--readme", type=pathlib.Path, default=DEFAULT_README)
    parser.add_argument("--check", action="store_true", help="Fail if README.md is out of sync")
    parser.add_argument("--selftest", action="store_true", help="Run offline selftest")
    args = parser.parse_args()

    if args.selftest:
        selftest()
        if not args.check:
            return 0

    cfg = tomllib.loads(args.config.read_text(encoding="utf-8"))
    rendered = render_benchmarks(cfg)
    current = args.readme.read_text(encoding="utf-8")
    updated = splice_readme(current, rendered)

    if args.check:
        if current != updated:
            print(
                f"ERROR: {args.readme} is out of sync with {args.config}. "
                "Run: python3 scripts/render_readme_benchmarks.py",
                file=sys.stderr,
            )
            return 1
        print("render_readme_benchmarks.py --check: PASS")
        return 0

    args.readme.write_text(updated, encoding="utf-8")
    print(f"Updated {args.readme} from {args.config}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
