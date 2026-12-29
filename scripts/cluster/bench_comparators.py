#!/usr/bin/env python3
"""Unified multi-tool comparator benchmark runner for PULSAR (#385).

Executes pinned black-box comparator commands (PULSAR, STAR, HISAT2, minimap2,
FRASER 2.0, OUTRIDER, Arriba, STAR-Fusion) and writes a standardized JSON record
containing `sizing` and `accuracy` blocks for `scripts/render_comparator_report.py`.

Usage:
  python3 scripts/cluster/bench_comparators.py --selftest
  python3 scripts/cluster/bench_comparators.py --spec run_spec.json --out report.json

A run fails (its record carries `error`, no throughput, and the exit status is 1) when `cmd` or its
optional untimed `score_cmd` exits non-zero or cannot be started, or when `accuracy_json` is not
(re)written by the run.
"""

from __future__ import annotations

import argparse
import json
import math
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


def file_stamp(path: Path) -> tuple[int, int, int] | None:
    """Identity of a file's current content; compared before/after a run, so clock skew does not matter."""
    try:
        st = path.stat()
    except OSError:
        return None
    return st.st_mtime_ns, st.st_size, st.st_ino


def load_accuracy(path: Path, before: tuple[int, int, int] | None) -> dict[str, Any]:
    """Read the run's accuracy file; raise when it is missing, left over from before the run, or not usable."""
    after = file_stamp(path)
    if after is None:
        raise ValueError(f"accuracy file missing: {path}")
    if after == before:
        raise ValueError(f"accuracy file older than the run: {path}")
    acc = json.loads(path.read_text())
    if not isinstance(acc, dict) or not acc:
        raise ValueError(f"accuracy file holds no metrics: {path}")
    bad = [k for k, v in acc.items() if isinstance(v, float) and not math.isfinite(v)]
    if bad:
        raise ValueError(f"non-finite accuracy metrics {bad}: {path}")
    return acc


def run_entry(entry: dict[str, Any], git_sha: str, cpu_model: str) -> dict[str, Any]:
    cmd: list[str] = list(entry["cmd"])
    work_dir = Path(entry["work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)
    n_reads = int(entry.get("n_reads", 0))
    use_gnu_time = Path("/usr/bin/time").exists()
    full_cmd = ["/usr/bin/time", "-v", *cmd] if use_gnu_time else cmd
    acc_path = Path(entry["accuracy_json"]) if "accuracy_json" in entry else None
    acc_before = file_stamp(acc_path) if acc_path else None

    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            full_cmd,
            cwd=entry.get("cwd"),
            capture_output=True,
            text=True,
            check=False,
        )
        exit_code, stderr = int(proc.returncode), proc.stderr
    except OSError as exc:
        exit_code, stderr = 127, str(exc)
    wall_s = round(max(time.monotonic() - t0, 1e-6), 4)
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)

    cpu_s, max_rss_mib = parse_gnu_time_v(stderr)
    if cpu_s is None:
        cpu_s = round(
            (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime), 4
        )
    if max_rss_mib is None:
        max_rss_mib = round(r1.ru_maxrss / 1024.0, 2)
    work_disk_mib = dir_size_mib(work_dir)

    accuracy: dict[str, Any] = dict(entry.get("accuracy", {}))
    error = f"exit code {exit_code}: {stderr.strip()[-300:]}" if exit_code != 0 else None
    score_cmd = entry.get("score_cmd")
    if error is None and score_cmd is not None:
        if not isinstance(score_cmd, list) or not score_cmd:
            error = "score_cmd must be a non-empty list"
        else:
            try:
                sproc = subprocess.run(
                    [str(a) for a in score_cmd],
                    cwd=entry.get("cwd"),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if sproc.returncode != 0:
                    error = f"score_cmd exit code {sproc.returncode}: {sproc.stderr.strip()[-300:]}"
            except OSError as exc:
                error = f"score_cmd: {exc}"
    if error is None and acc_path is not None:
        try:
            accuracy.update(load_accuracy(acc_path, acc_before))
        except (OSError, ValueError) as exc:
            error = str(exc)
    # A failed run has no throughput or accuracy: its wall time measures the crash.
    if error is not None:
        accuracy = {}
    reads_per_s = round(n_reads / wall_s, 1) if n_reads > 0 and error is None else 0.0

    sizing = {
        "dataset": str(entry["dataset"]),
        "tool": str(entry["tool"]),
        "tool_version": str(entry["tool_version"]),
        "cpu_model": cpu_model,
        "threads": int(entry.get("threads", 1)),
        "wall_s": wall_s,
        "cpu_s": cpu_s,
        "max_rss_mib": max_rss_mib,
        "work_disk_mib": work_disk_mib,
        "reads_per_s": reads_per_s,
        "exit_code": exit_code,
        "git_sha": git_sha,
        "seed": int(entry.get("seed", 42)),
    }
    record = {
        "domain": str(entry.get("domain", "alignment")),
        "sizing": sizing,
        "accuracy": accuracy,
    }
    if error is not None:
        record["error"] = error
    return record


def validate_report(report: dict[str, Any]) -> None:
    assert report.get("schema_version") == SCHEMA_VERSION
    runs = report.get("runs")
    assert isinstance(runs, list) and len(runs) > 0
    for r in runs:
        sizing = r["sizing"]
        for key in REQUIRED_SIZING_KEYS:
            assert key in sizing, f"missing sizing key: {key}"


def run_spec(spec_path: Path, out: Path) -> int:
    """Run every entry, write the report (failed runs included), and return 1 if any run failed."""
    spec = json.loads(spec_path.read_text())
    git_sha = detect_git_sha()
    cpu_model = detect_cpu_model()
    runs = [run_entry(entry, git_sha=git_sha, cpu_model=cpu_model) for entry in spec["runs"]]
    report = {"schema_version": SCHEMA_VERSION, "runs": runs}
    validate_report(report)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n")
    failed = [r for r in runs if "error" in r]
    for r in failed:
        print(f"FAILED {r['sizing']['tool']} ({r['sizing']['dataset']}): {r['error']}", file=sys.stderr)
    return 1 if failed else 0


def selftest() -> int:
    with tempfile.TemporaryDirectory(prefix="pulsar-bench-selftest-") as tmp:
        work = Path(tmp) / "work"
        acc_path = Path(tmp) / "acc.json"
        write_acc = (
            "import json, sys; json.dump({'mapping_f1': 0.992, 'indel_f1': 0.933}, open(sys.argv[1], 'w'))"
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
            "cmd": [sys.executable, "-c", write_acc, str(acc_path)],
            "accuracy_json": str(acc_path),
        }
        spec, out = Path(tmp) / "spec.json", Path(tmp) / "report.json"

        def bench(**overrides: Any) -> tuple[int, dict[str, Any]]:
            spec.write_text(json.dumps({"runs": [entry | overrides]}))
            rc = run_spec(spec, out)
            return rc, json.loads(out.read_text())["runs"][0]

        rc, rec = bench()
        assert rc == 0 and "error" not in rec and rec["sizing"]["exit_code"] == 0
        assert rec["sizing"]["reads_per_s"] > 0
        assert rec["accuracy"]["indel_f1"] == 0.933
        # Untimed `score_cmd`: runs after `cmd`, writes accuracy_json without polluting wall_s or work_disk_mib.
        noop = [sys.executable, "-c", "pass"]
        slow_score = (
            "import json, pathlib, sys, time; time.sleep(0.3); "
            "pathlib.Path(sys.argv[2]).write_bytes(b'x' * (2 << 20)); "
            "json.dump({'mapping_f1': 0.995}, open(sys.argv[1], 'w'))"
        )
        score_blob = work / "score_only.bin"
        rc, rec = bench(
            cmd=["true"],
            score_cmd=[sys.executable, "-c", slow_score, str(acc_path), str(score_blob)],
        )
        assert rc == 0 and "error" not in rec and rec["accuracy"]["mapping_f1"] == 0.995
        assert rec["sizing"]["wall_s"] < 0.25, rec["sizing"]
        assert rec["sizing"]["work_disk_mib"] == 0.0 and score_blob.exists(), rec["sizing"]
        score_blob.unlink()
        # Failed `cmd` must skip `score_cmd`.
        sentinel = Path(tmp) / "should_not_exist"
        rc, rec = bench(
            cmd=["false"],
            score_cmd=[sys.executable, "-c", "import pathlib, sys; pathlib.Path(sys.argv[1]).touch()", str(sentinel)],
        )
        assert rc == 1 and not sentinel.exists()
        # Failures must never look like fast runs: crash, unstartable tool, stale/missing accuracy, bad score_cmd.
        for bad in (
            {"cmd": ["false"]},
            {"cmd": [str(Path(tmp) / "no-such-tool")]},
            {"cmd": noop},
            {"cmd": noop, "accuracy_json": str(Path(tmp) / "missing.json")},
            {"cmd": noop, "score_cmd": ["false"]},
            {"cmd": noop, "score_cmd": [str(Path(tmp) / "no-such-scorer")]},
            {"cmd": noop, "score_cmd": []},
        ):
            rc, rec = bench(**bad)
            assert rc == 1 and rec["error"] and rec["accuracy"] == {}, bad
            assert rec["sizing"]["reads_per_s"] == 0.0, bad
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

    return run_spec(args.spec, args.out)


if __name__ == "__main__":
    raise SystemExit(main())
