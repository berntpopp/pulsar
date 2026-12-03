#!/usr/bin/env python3
"""Unified multi-tool comparator benchmark runner for PULSAR (#385).

Executes pinned black-box comparator commands (PULSAR, STAR, HISAT2, minimap2,
FRASER 2.0, OUTRIDER, Arriba, STAR-Fusion) and writes a standardized JSON record
containing `sizing` and `accuracy` blocks for `scripts/render_comparator_report.py`.

Usage:
  python3 scripts/cluster/bench_comparators.py --selftest
  python3 scripts/cluster/bench_comparators.py --spec run_spec.json --out report.json
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import re
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "1.0"
REQUIRED_SIZING_KEYS = (
    "dataset",
    "tool",
    "tool_version",
    "cpu_model",
    "threads",
    "wall_s",
    "cpu_s",
    "max_rss_mib",
    "work_disk_mib",
    "reads_per_s",
    "exit_code",
    "git_sha",
    "seed",
)


def detect_cpu_model() -> str:
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="replace").splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def detect_git_sha() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        )
        return out.strip()
    except Exception:
        return "unknown"


def dir_size_mib(path: Path) -> float:
    if not path.exists():
        return 0.0
    total = 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += (Path(root) / name).stat().st_size
            except OSError:
                pass
    return round(total / (1024.0 * 1024.0), 3)


def parse_gnu_time_v(stderr_text: str) -> tuple[float | None, float | None]:
    """Extract (cpu_s, max_rss_mib) from the trailing `/usr/bin/time -v` stanza if present."""
    user_m = re.findall(r"User time \(seconds\):\s*([0-9.]+)", stderr_text)
    sys_m = re.findall(r"System time \(seconds\):\s*([0-9.]+)", stderr_text)
    rss_m = re.findall(r"Maximum resident set size \(kbytes\):\s*([0-9]+)", stderr_text)
    cpu_s = (
        round(float(user_m[-1]) + float(sys_m[-1]), 3)
        if (user_m and sys_m)
        else None
    )
    rss_mib = round(int(rss_m[-1]) / 1024.0, 2) if rss_m else None
    return cpu_s, rss_mib


def run_entry(entry: dict[str, Any], git_sha: str, cpu_model: str) -> dict[str, Any]:
    cmd: list[str] = list(entry["cmd"])
    work_dir = Path(entry["work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)
    n_reads = int(entry.get("n_reads", 0))
    use_gnu_time = Path("/usr/bin/time").exists()
    full_cmd = ["/usr/bin/time", "-v", *cmd] if use_gnu_time else cmd

    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.monotonic()
    proc = subprocess.run(
        full_cmd,
        cwd=entry.get("cwd"),
        capture_output=True,
        text=True,
        check=False,
    )
    wall_s = round(max(time.monotonic() - t0, 1e-6), 4)
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)

    cpu_s, max_rss_mib = parse_gnu_time_v(proc.stderr)
    if cpu_s is None:
        cpu_s = round(
            (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime), 4
        )
    if max_rss_mib is None:
        max_rss_mib = round(r1.ru_maxrss / 1024.0, 2)

    reads_per_s = round(n_reads / wall_s, 1) if n_reads > 0 else 0.0
    accuracy: dict[str, Any] = dict(entry.get("accuracy", {}))
    if "accuracy_json" in entry and Path(entry["accuracy_json"]).exists():
        accuracy.update(json.loads(Path(entry["accuracy_json"]).read_text()))

    sizing = {
        "dataset": str(entry["dataset"]),
        "tool": str(entry["tool"]),
        "tool_version": str(entry["tool_version"]),
        "cpu_model": cpu_model,
        "threads": int(entry.get("threads", 1)),
        "wall_s": wall_s,
        "cpu_s": cpu_s,
        "max_rss_mib": max_rss_mib,
        "work_disk_mib": dir_size_mib(work_dir),
        "reads_per_s": reads_per_s,
        "exit_code": int(proc.returncode),
        "git_sha": git_sha,
        "seed": int(entry.get("seed", 42)),
    }
    return {
        "domain": str(entry.get("domain", "alignment")),
        "sizing": sizing,
        "accuracy": accuracy,
    }


def validate_report(report: dict[str, Any]) -> None:
    assert report.get("schema_version") == SCHEMA_VERSION
    runs = report.get("runs")
    assert isinstance(runs, list) and len(runs) > 0
    for r in runs:
        sizing = r["sizing"]
        for key in REQUIRED_SIZING_KEYS:
            assert key in sizing, f"missing sizing key: {key}"


def selftest() -> int:
    with tempfile.TemporaryDirectory(prefix="pulsar-bench-selftest-") as tmp:
        work = Path(tmp) / "work"
        acc_path = Path(tmp) / "acc.json"
        acc_path.write_text(
            json.dumps({"mapping_f1": 0.992, "junction_f1_0bp": 0.961, "indel_f1": 0.933})
        )
        entry = {
            "domain": "sr_alignment",
            "dataset": "selftest_sr",
            "tool": "PULSAR",
            "tool_version": "0.24.0",
            "threads": 4,
            "n_reads": 10000,
            "seed": 42,
            "work_dir": str(work),
            "cmd": [sys.executable, "-c", "print('ok')"],
            "accuracy_json": str(acc_path),
        }
        rec = run_entry(entry, git_sha=detect_git_sha(), cpu_model=detect_cpu_model())
        report = {"schema_version": SCHEMA_VERSION, "runs": [rec]}
        validate_report(report)
        assert rec["sizing"]["exit_code"] == 0
        assert rec["sizing"]["reads_per_s"] > 0
        assert rec["accuracy"]["indel_f1"] == 0.933
    print("bench_comparators.py --selftest: PASS")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="PULSAR comparator benchmark runner")
    ap.add_argument("--spec", type=Path, help="JSON spec file listing benchmark runs")
    ap.add_argument("--out", type=Path, help="Output standardized JSON report path")
    ap.add_argument("--selftest", action="store_true", help="Run offline schema selftest")
    args = ap.parse_args()

    if args.selftest:
        return selftest()
    if not args.spec or not args.out:
        ap.error("provide --spec and --out (or --selftest)")

    spec = json.loads(args.spec.read_text())
    git_sha = detect_git_sha()
    cpu_model = detect_cpu_model()
    runs = [run_entry(entry, git_sha=git_sha, cpu_model=cpu_model) for entry in spec["runs"]]
    report = {"schema_version": SCHEMA_VERSION, "runs": runs}
    validate_report(report)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
