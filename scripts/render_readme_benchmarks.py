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
        "<!-- Generated from docs/benchmarks/benchmarks.toml by scripts/render_readme_benchmarks.py -->",
        "",
        f"Measured on one human sample, {meta['human_dataset']}, with {meta['hardware']}. Results are current as of {meta['release']}. See the [benchmark report](docs/benchmarks/current-release.md) for methods and full results.",
        "",
        "### Speed and memory",
        "",
        "| Dataset | **pulsar** time | Comparator time | Speedup | **pulsar** RAM | Comparator RAM | Comparator |",
        "|---|---:|---:|---:|---:|---:|---|",
    ]
    for row in cfg["speed"]:
        lines.append(
            f"| {row['dataset']} | **{row['pulsar_time']}** | {row['comparator_time']} | **{row['speedup']}** | **{row['pulsar_ram']}** | {row['comparator_ram']} | `{row['comparator']}` |"
        )

    lines += [
        "",
        cfg["speed_note"]["text"],
        "",
        "### SNP accuracy",
        "",
        "F1 with `(Precision / Recall)` at higher depth, plus low-depth `DP >= 4` F1 (`pulsar vs comparator`). Bold marks the higher F1.",
        "",
        "| Dataset | **pulsar** | Comparator | `DP >= 4` F1 | Compared with |",
        "|---|---:|---:|---:|---|",
    ]
    for row in cfg["snp_accuracy"]:
        lines.append(
            f"| {row['dataset']} | {row['pulsar_hi']} | {row['comparator_hi']} | {row['dp4_f1']} | `{row['comparator']}` |"
        )

    lines += ["", cfg["snp_notes"]["text"]]

    lines += [
        "",
        "### Simulated data",
        "",
        f"Measured with v0.22 to v0.27, mostly on reads and cohorts from [`{meta['simulator']}`]({meta['simulator_url']}), a simulator by the same author. Bold marks the stronger score.",
        "",
        "| Capability | Metric | **pulsar** | Comparator | Compared with |",
        "|---|---|---:|---:|---|",
    ]
    for row in cfg["simulated_capabilities"]:
        lines.append(
            f"| {row['capability']} | {row['metric']} | {row['pulsar_result']} | {row['comparator_result']} | {row['comparator']} |"
        )

    lines += ["", cfg["simulated_note"]["text"]]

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
    assert "### Simulated data" in out
    dummy = f"# Title\n\n{START_MARKER}\nSTALE\n{END_MARKER}\n\n## Next\n"
    updated = splice_readme(dummy, out)
    assert updated == splice_readme(updated, out), "splice_readme must be idempotent"
    assert "## Next" in updated and "STALE" not in updated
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
