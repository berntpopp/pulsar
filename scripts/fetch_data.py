#!/usr/bin/env python3
"""Download and verify external public RNA-seq, reference, VCF, and FRASER datasets.

Uses only the Python 3.12 standard library (zero external dependencies).
Reads `data_manifest.toml`, verifies SHA-256 and exact byte sizes in `data/raw/`,
and exports compact (< 50 KB) deterministic test fixtures to `fixtures/`.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import tomllib
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "data_manifest.toml"
RAW_DIR = ROOT / "data" / "raw"
FIXTURES_DIR = ROOT / "fixtures"
USER_AGENT = "PULSAR-DataFetcher/0.1 (+https://github.com/berntpopp/PULSAR)"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def download_url(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
        while chunk := resp.read(65536):
            out.write(chunk)
    tmp.replace(dest)


def fetch_manifest_files() -> None:
    manifest = tomllib.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        rel_path = entry["path"]
        expected_sha = entry["sha256"]
        expected_size = entry["size"]
        dest = RAW_DIR / rel_path
        if (
            dest.exists()
            and dest.stat().st_size == expected_size
            and sha256_file(dest) == expected_sha
        ):
            print(f"[OK] {rel_path} ({expected_size} B)")
            continue
        last_err: Exception | None = None
        for u in [entry["url"], *entry.get("fallback_urls", [])]:
            try:
                print(f"[DL] {rel_path} <- {u}")
                download_url(u, dest)
                actual_size = dest.stat().st_size
                actual_sha = sha256_file(dest)
                if actual_size != expected_size or actual_sha != expected_sha:
                    raise RuntimeError(
                        f"Checksum/size mismatch for {rel_path}: "
                        f"got ({actual_size}, {actual_sha}), "
                        f"expected ({expected_size}, {expected_sha})"
                    )
                print(f"[OK] {rel_path} verified ({expected_size} B)")
                last_err = None
                break
            except Exception as err:  # noqa: BLE001
                last_err = err
        if last_err is not None:
            raise RuntimeError(f"Failed to fetch {rel_path}: {last_err}") from last_err


def export_fraser_fixture() -> None:
    """Export compact (< 30 KB) FRASER 2.0 TIMMDC1/MCOLN1 count fixture with provenance."""
    junc_gz = RAW_DIR / "fraser" / "raw_junction_counts.tsv.gz"
    site_gz = RAW_DIR / "fraser" / "raw_site_counts.tsv.gz"
    junctions = []
    with gzip.open(junc_gz, "rt", encoding="utf-8") as f:
        hdr = f.readline().strip().split("\t")
        sample_names = hdr[5:17]
        for line in f:
            cols = line.strip().split("\t")
            junctions.append(
                {
                    "chrom": cols[0],
                    "start_1b": int(cols[1]),
                    "end_1b": int(cols[2]),
                    "strand": cols[4],
                    "counts": [int(x) for x in cols[5:17]],
                    "start_id": int(cols[17]),
                    "end_id": int(cols[18]),
                }
            )
    sites = []
    with gzip.open(site_gz, "rt", encoding="utf-8") as f:
        f.readline()
        for line in f:
            cols = line.strip().split("\t")
            sites.append(
                {
                    "chrom": cols[0],
                    "start_1b": int(cols[1]),
                    "end_1b": int(cols[2]),
                    "site_id": int(cols[5]),
                    "site_type": cols[6],
                    "counts": [int(x) for x in cols[7:19]],
                }
            )
    FIXTURES_DIR.mkdir(parents=True, exist_ok=True)
    out = FIXTURES_DIR / "fraser_timmdc1_mcoln1_counts.json"
    payload = {
        "provenance": (
            "Derived from gagneurlab/FRASER inst/extdata/raw_{junction,site}_counts.tsv.gz "
            "(MIT License; Scheller et al. 2023 Nat Commun 14:1229, doi:10.1038/s41467-023-36585-w; "
            "Kremer et al. 2017 Nat Commun 8:15824 TIMMDC1 & MCOLN1 rare-disease cohort)."
        ),
        "samples": sample_names,
        "junctions": junctions,
        "sites": sites,
    }
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[FIXTURE] {out.relative_to(ROOT)} ({out.stat().st_size} B)")


if __name__ == "__main__":
    fetch_manifest_files()
    export_fraser_fixture()
