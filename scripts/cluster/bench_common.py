#!/usr/bin/env python3
"""Shared by the `run_b*.py` / `run_h6_wg_fast.py` runners: identity of the benchmarked binary and the
H9A (HG002) gate, kept equal to `pulsar_eval::h9_giab::evaluate_against_giab_truth`.

Usage: python3 scripts/cluster/bench_common.py --selftest
"""

from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

MIN_ASSESSED_PAIRS = 10  # fewer phased pairs cannot show a switch error rate


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pulsar_identity(pulsar_bin: Path) -> dict:
    """Version, commit and hash of the binary that is run, asked from the binary itself.

    The checkout that holds this script may be at another commit. Binaries older than v0.25 print
    only their version; their commit is then `unknown`, never the checkout's.
    """
    out = subprocess.run(
        [str(pulsar_bin), "--version", "--verbose"], capture_output=True, text=True, check=True
    ).stdout
    fields = dict(ln.split(maxsplit=1) for ln in out.splitlines() if len(ln.split()) >= 2)
    if "pulsar" not in fields:
        raise ValueError(f"{pulsar_bin} --version printed no version: {out!r}")
    return {
        "version": fields["pulsar"],
        "git_sha": fields.get("git_sha", "unknown"),
        "git_dirty": fields.get("git_dirty") == "true",
        "binary_sha256": sha256_file(pulsar_bin),
    }


def whatshap_metrics(tsv_text: str) -> dict:
    """Sum `whatshap compare --tsv-pairwise` rows; raises on missing columns or values."""
    rows = list(csv.DictReader(tsv_text.lstrip("#").splitlines(), delimiter="\t"))
    if not rows:
        raise ValueError("no data rows in whatshap compare TSV")

    def total(col: str) -> int:
        return sum(int(r[col]) for r in rows)

    pairs, covered = total("all_assessed_pairs"), total("covered_variants")
    switches, hamming = total("all_switches"), total("blockwise_hamming")
    flips = sum(int(n) for r in rows for n in r["all_switchflips"].split("/"))
    return {
        "phased_adjacent_pairs": pairs,
        "switch_errors": switches,
        "switch_error_rate": switches / pairs if pairs else 0.0,
        "switch_flip_rate": flips / pairs if pairs else 0.0,
        "blockwise_hamming_rate": hamming / covered if covered else 0.0,
    }


def junction_coords(tsv_path: Path) -> list[tuple[str, int, int]]:
    """`(chrom, intron start, intron end)`, 0-based half-open, of a PULSAR `--out-fraser` table or a
    pulsar-sim `truth_outliers.tsv`; raises when the file or a column is missing or a value is not a number."""
    with tsv_path.open(encoding="utf-8", newline="") as fh:
        rows = csv.DictReader((ln for ln in fh if ln.strip()), delimiter="\t")
        names = rows.fieldnames or []
        for start, end in (("donor_0b", "acceptor_0b"), ("intron_start_0b", "intron_end_0b")):
            if {"chrom", start, end} <= set(names):
                return [(r["chrom"], int(r[start]), int(r[end])) for r in rows]
    raise ValueError(f"{tsv_path}: no junction columns in {names}")


def evaluate_hg002_gate(g: dict) -> bool:
    expressed = int(g.get("expressed_truth_variants", 0))
    subsample = g.get("ont_total_reads", 10**9) <= 100_000 and expressed < 1000
    min_tp = max(15, expressed >> 5) if subsample else 500
    return bool(
        g.get("external_oracle_verified", False)
        and g.get("phased_adjacent_pairs", 0) >= MIN_ASSESSED_PAIRS
        and (
            g.get("snp_f1", 0.0) >= 0.85
            or (
                g.get("snp_precision", 0.0) >= 0.80
                and g.get("true_positive_snps", 0) >= min_tp
                and g.get("snp_recall", 0.0) >= 0.03
            )
        )
        and g.get("switch_error_rate", 1.0) <= 0.05
        and g.get("blockwise_hamming_rate", 1.0) <= 0.05
    )


def selftest() -> int:
    good = {
        "external_oracle_verified": True, "ont_total_reads": 75_000, "expressed_truth_variants": 644,
        "true_positive_snps": 20, "snp_precision": 0.8333, "snp_recall": 0.031, "snp_f1": 0.06,
        "phased_adjacent_pairs": 13, "switch_error_rate": 0.0, "blockwise_hamming_rate": 0.0,
    }  # fmt: skip
    assert evaluate_hg002_gate(good)
    for bad in (
        {"external_oracle_verified": False}, {"phased_adjacent_pairs": 0}, {"phased_adjacent_pairs": 9},
        {"snp_recall": 0.029}, {"snp_precision": 0.79}, {"snp_precision": float("nan")},
        {"true_positive_snps": 19}, {"ont_total_reads": 200_000}, {"switch_error_rate": 0.06},
        {"switch_error_rate": float("nan")}, {"blockwise_hamming_rate": 0.06},
    ):  # fmt: skip
        assert not evaluate_hg002_gate(good | bad), bad
    assert not evaluate_hg002_gate({})

    hdr = "#sample\tcovered_variants\tall_assessed_pairs\tall_switches\tall_switchflips\tblockwise_hamming\n"
    m = whatshap_metrics(hdr + "HG002\t0\t0\t0\t0/0\t0\nHG002\t30\t20\t1\t1/2\t3\n")
    assert m["phased_adjacent_pairs"] == 20 and m["switch_error_rate"] == 0.05
    assert m["switch_flip_rate"] == 0.15 and m["blockwise_hamming_rate"] == 0.1
    for text in ("", hdr, hdr + "HG002\t30\tnan\t1\t1/2\t3\n", "#sample\tx\nHG002\t1\n"):
        try:
            whatshap_metrics(text)
        except (ValueError, KeyError):
            continue
        raise AssertionError(f"accepted {text!r}")

    with tempfile.TemporaryDirectory(prefix="pulsar-bench-common-") as tmp:
        # Headers of pulsar-sim v0.2.6 `truth_outliers.tsv` and PULSAR `--out-fraser` (first columns).
        tsv = Path(tmp) / "j.tsv"
        for text, want in (
            ("sample_id\tgene_id\tjunction_id\tchrom\tintron_start_0b\tintron_end_0b\nS\tG\tJ\tchr1\t5\t9\n", 1),
            ("sample_id\tchrom\tdonor_0b\tacceptor_0b\nS\tchr1\t5\t9\n", 1),
            ("sample_id\tchrom\tdonor_0b\tacceptor_0b\n", 0),
            ("chrom\tstart\tend\nchr1\t5\t9\n", None),
            ("chrom\tdonor_0b\tacceptor_0b\nchr1\tx\t9\n", None),
            ("", None),
        ):
            tsv.write_text(text)
            try:
                coords = junction_coords(tsv)
            except ValueError:
                coords = None
            assert coords == (None if want is None else [("chr1", 5, 9)] * want), text

        stub = Path(tmp) / "pulsar"
        for body, want in (
            ("echo pulsar 9.9.9; echo git_sha abc; echo git_dirty true", ("9.9.9", "abc", True)),
            ("echo pulsar 0.10.0", ("0.10.0", "unknown", False)),
            ("exit 1", None),
            ("true", None),
        ):
            stub.write_text(f"#!/bin/sh\n{body}\n")
            stub.chmod(0o755)
            try:
                got = pulsar_identity(stub)
            except (subprocess.CalledProcessError, ValueError):
                got = None
            assert (got and (got["version"], got["git_sha"], got["git_dirty"])) == want, body
    print("bench_common.py --selftest: PASS")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] != ["--selftest"]:
        raise SystemExit(__doc__)
    raise SystemExit(selftest())
