#!/usr/bin/env python3
"""Download and verify external public RNA-seq, reference, VCF, and FRASER datasets.

Uses only the Python 3.12 standard library (zero external dependencies).
Reads `data_manifest.toml`, verifies SHA-256 and exact byte sizes in `data/raw/`,
supports `--verify`, `--tier`, and `--id`, and exports compact (< 100 KB)
deterministic test fixtures to `fixtures/`.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import tomllib
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "data_manifest.toml"
RAW_DIR = ROOT / "data" / "raw"
FIXTURES_DIR = ROOT / "fixtures"
USER_AGENT = "PULSAR-DataFetcher/0.6 (+https://github.com/berntpopp/PULSAR)"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def rel_or_abs(path: Path) -> Path:
    return path.relative_to(ROOT) if path.is_relative_to(ROOT) else path


def check_size_and_sha(path: Path, label: str, size: int, sha: str) -> None:
    got = (path.stat().st_size, sha256_file(path))
    if got != (size, sha):
        raise RuntimeError(f"Checksum/size mismatch for {label}: got {got}, expected {(size, sha)}")


def download_url(url: str, dest: Path, entry: dict) -> None:
    """Download `url` to `<dest>.part` and move it to `dest` only once size and SHA-256 match `entry`."""
    subsample_reads: int | None = entry.get("subsample_reads")
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        if subsample_reads is not None:
            if shutil.which("gzip") is None:
                raise RuntimeError(
                    "GNU 'gzip' binary is required in PATH for reproducible subsample_reads compression"
                )
            n_lines = subsample_reads * 4
            with (
                urllib.request.urlopen(req, timeout=180) as resp,
                gzip.GzipFile(fileobj=resp) as gz_in,
                tmp.open("wb") as out_fh,
            ):
                proc = subprocess.Popen(
                    ["gzip", "-1", "-n"],
                    stdin=subprocess.PIPE,
                    stdout=out_fh,
                )
                try:
                    assert proc.stdin is not None
                    for _ in range(n_lines):
                        line = gz_in.readline()
                        if not line:
                            break
                        proc.stdin.write(line)
                finally:
                    if proc.stdin is not None:
                        proc.stdin.close()
                    rc = proc.wait()
                if rc != 0:
                    raise RuntimeError(f"gzip -1 -n exited with code {rc}")
        else:
            with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
                while chunk := resp.read(65536):
                    out.write(chunk)
        check_size_and_sha(tmp, f"{entry['id']} ({entry['path']})", entry["size"], entry["sha256"])
        tmp.replace(dest)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise


def select_entries(
    manifest: dict, tier: str, only_id: str | None
) -> list[dict]:
    files = manifest.get("files", [])
    seen_ids: set[str] = set()
    for entry in files:
        eid = entry.get("id")
        if not eid:
            raise RuntimeError(f"Manifest entry missing 'id': {entry.get('path')}")
        if eid in seen_ids:
            raise RuntimeError(f"Duplicate manifest id '{eid}'")
        seen_ids.add(eid)
        for req_key in ("path", "url", "sha256", "size", "licence", "citation"):
            if req_key not in entry:
                raise RuntimeError(f"Manifest entry '{eid}' missing '{req_key}'")

    if only_id is not None:
        matched = [e for e in files if e["id"] == only_id]
        if not matched:
            raise RuntimeError(f"Unknown manifest id '{only_id}'")
        return matched
    if tier == "all":
        return files
    if tier == "default":
        return [e for e in files if e.get("tier", "default") == "default"]
    return [e for e in files if e.get("tier", "default") == tier]


def verify_or_fetch(
    raw_dir: Path,
    tier: str = "default",
    only_id: str | None = None,
    verify_only: bool = False,
    manifest_path: Path = MANIFEST_PATH,
) -> None:
    if not manifest_path.exists():
        raise RuntimeError(f"Missing manifest: {manifest_path}")
    manifest = tomllib.loads(manifest_path.read_text(encoding="utf-8"))
    entries = select_entries(manifest, tier, only_id)
    if not entries:
        raise RuntimeError(f"No manifest entries for tier '{tier}': nothing was verified")
    for entry in entries:
        eid = entry["id"]
        rel_path = entry["path"]
        expected_sha = entry["sha256"]
        expected_size = entry["size"]
        dest = raw_dir / rel_path
        if not dest.resolve().is_relative_to(raw_dir.resolve()):
            raise RuntimeError(f"Path traversal detected for {eid}: {rel_path}")
        if dest.exists():
            try:
                check_size_and_sha(dest, f"{eid} ({rel_path})", expected_size, expected_sha)
                print(f"[OK] {eid}: {rel_path} ({expected_size} B)")
                continue
            except RuntimeError as err:
                if verify_only:
                    raise RuntimeError(f"[FAIL] {err}") from err
                # Tests only check that a file exists, so a bad one must not stay at its final path.
                bad = dest.with_name(dest.name + ".mismatch")
                dest.replace(bad)
                print(f"[BAD] {err}; moved to {bad.name}", file=sys.stderr)
        elif verify_only:
            raise RuntimeError(f"[FAIL] Missing required file for {eid}: {dest}")

        last_err: Exception | None = None
        for u in [entry["url"], *entry.get("fallback_urls", [])]:
            try:
                print(f"[DL] {eid}: {rel_path} <- {u}")
                download_url(u, dest, entry)
                print(f"[OK] {eid}: {rel_path} verified ({expected_size} B)")
                last_err = None
                break
            except Exception as err:  # noqa: BLE001
                last_err = err
        if last_err is not None:
            raise RuntimeError(f"Failed to fetch {eid} ({rel_path}): {last_err}") from last_err


def export_fraser_fixture(raw_dir: Path) -> None:
    """Export compact (< 100 KB) FRASER 2.0 TIMMDC1/MCOLN1 count fixture with provenance."""
    junc_gz = raw_dir / "fraser" / "raw_junction_counts.tsv.gz"
    site_gz = raw_dir / "fraser" / "raw_site_counts.tsv.gz"
    if not junc_gz.exists() or not site_gz.exists():
        return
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
    print(f"[FIXTURE] {rel_or_abs(out)} ({out.stat().st_size} B)")


def selftest() -> int:
    """Offline: a good file is fetched, a wrong hash never reaches the final path, stale files are replaced."""

    def fails(fn) -> bool:
        try:
            fn()
        except RuntimeError:
            return True
        return False

    with tempfile.TemporaryDirectory(prefix="pulsar-fetch-selftest-") as tmp:
        root = Path(tmp)
        (src := root / "src.txt").write_bytes(b"payload\n")
        good = hashlib.sha256(b"payload\n").hexdigest()

        def fetch(sha: str, verify_only: bool = False, tier: str = "default") -> None:
            (root / "m.toml").write_text(
                f'[[files]]\nid = "x"\npath = "d/x.txt"\nurl = "{src.as_uri()}"\nsha256 = "{sha}"\n'
                'size = 8\nlicence = "none"\ncitation = "none"\n'
            )
            verify_or_fetch(root / "raw", tier, None, verify_only, root / "m.toml")

        dest = root / "raw" / "d" / "x.txt"
        ok = [
            fails(lambda: fetch("0" * 64)) and not any(dest.parent.iterdir()),
            fails(lambda: fetch(good, verify_only=True)),
            not fails(lambda: fetch(good)) and dest.read_bytes() == b"payload\n",
            not fails(lambda: fetch(good, verify_only=True)),
            fails(lambda: fetch(good, tier="h9_large")),
        ]
        dest.write_bytes(b"stale!!\n")
        ok.append(fails(lambda: fetch(good, verify_only=True)))
        ok.append(fails(lambda: fetch("0" * 64)) and not dest.exists())
    if not all(ok):
        print(f"fetch_data.py --selftest: FAIL {ok}", file=sys.stderr)
        return 1
    print("fetch_data.py --selftest: PASS")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify existing files against data_manifest.toml without downloading",
    )
    parser.add_argument(
        "--tier",
        default="default",
        choices=["default", "h9_large", "all"],
        help="Dataset tier to verify or fetch (default: default)",
    )
    parser.add_argument(
        "--id",
        dest="only_id",
        default=None,
        help="Verify or fetch a single manifest entry by id",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=RAW_DIR,
        help="Override path to data/raw directory",
    )
    parser.add_argument("--selftest", action="store_true", help="Run the offline selftest")
    args = parser.parse_args()
    if args.selftest:
        return selftest()
    try:
        verify_or_fetch(
            raw_dir=args.raw_dir,
            tier=args.tier,
            only_id=args.only_id,
            verify_only=args.verify,
        )
        if not args.verify and args.only_id is None and args.tier in ("default", "all"):
            export_fraser_fixture(args.raw_dir)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
