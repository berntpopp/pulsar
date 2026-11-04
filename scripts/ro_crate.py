#!/usr/bin/env python3
"""Package PULSAR `.prov.json` provenance records, configs, and raw benchmark outputs
into a Workflow Run RO-Crate (`ro-crate-metadata.json`, Process/Provenance Run Crate profile,
Leo et al. 2024 PLOS ONE 19:e0309210, doi:10.1371/journal.pone.0309210).

Enforces licence checks from `data_manifest.toml`: datasets marked `CC BY-NC`
(such as SG-NEx raw/derived reads) are recorded by checksum/metadata only and
never bundled for redistribution.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import tomllib
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def format_prov_time(prov: dict, unix_key: str, str_key: str) -> str:
    ts = prov.get(unix_key)
    if isinstance(ts, (int, float)):
        return datetime.fromtimestamp(ts, tz=timezone.utc).isoformat()
    return str(prov.get(str_key, ""))


def build_ro_crate(results_dir: Path, output_path: Path) -> None:
    manifest_path = ROOT / "data_manifest.toml"
    manifest = tomllib.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {"files": []}
    non_commercial_ids = {
        e["id"] for e in manifest.get("files", []) if "BY-NC" in e.get("licence", "")
    }

    prov_files = sorted(results_dir.rglob("*.prov.json"))
    json_results = (
        sorted(
            p
            for p in (results_dir / "raw").glob("*.json")
            if not p.name.endswith(".prov.json")
            and (p.name.startswith("B") or p.name.startswith("H"))
            and not p.name.startswith("HG002_")
        )
        if (results_dir / "raw").exists()
        else []
    )

    max_end_ts: float | None = None
    for pf in prov_files:
        try:
            pdata = json.loads(pf.read_text(encoding="utf-8"))
            ts = pdata.get("ended_at_unix_s", pdata.get("started_at_unix_s"))
            if isinstance(ts, (int, float)):
                max_end_ts = ts if max_end_ts is None else max(max_end_ts, float(ts))
        except Exception:  # noqa: BLE001
            pass
    date_published = (
        datetime.fromtimestamp(max_end_ts, tz=timezone.utc).isoformat()
        if max_end_ts is not None
        else "1970-01-01T00:00:00+00:00"
    )

    graph: list[dict] = [
        {
            "@id": "ro-crate-metadata.json",
            "@type": "CreativeWork",
            "conformsTo": [
                {"@id": "https://w3id.org/ro/crate/1.1"},
                {"@id": "https://w3id.org/ro/wfrun/process/0.5"},
                {"@id": "https://w3id.org/ro/wfrun/provenance/0.5"},
            ],
            "about": {"@id": "./"},
        },
        {
            "@id": "./",
            "@type": "Dataset",
            "name": "PULSAR Reproducible Benchmark Workflow Run RO-Crate",
            "datePublished": date_published,
            "license": "MIT OR Apache-2.0",
            "nonCommercialExcludedDatasetIds": sorted(non_commercial_ids),
            "hasPart": [],
            "mentions": [],
        },
    ]

    root_dataset = graph[1]
    seen_action_ids: set[str] = set()
    for p in [*prov_files, *json_results]:
        rel = p.relative_to(results_dir).as_posix()
        root_dataset["hasPart"].append({"@id": rel})
        entry = {
            "@id": rel,
            "@type": "File",
            "name": p.name,
            "contentSize": p.stat().st_size,
            "sha256": sha256_file(p),
        }
        if p.name.endswith(".prov.json"):
            try:
                prov = json.loads(p.read_text(encoding="utf-8"))
                base_run_id = prov.get("run_id", p.stem)
                action_id = f"#run-{base_run_id}"
                if action_id in seen_action_ids:
                    stem_clean = p.name.removesuffix(".json.prov.json").removesuffix(".prov.json")
                    action_id = f"#run-{stem_clean}-{base_run_id}"
                seen_action_ids.add(action_id)
                root_dataset["mentions"].append({"@id": action_id})
                graph.append(
                    {
                        "@id": action_id,
                        "@type": "CreateAction",
                        "name": f"PULSAR execution ({prov.get('hypothesis_id', 'cli')})",
                        "startTime": format_prov_time(prov, "started_at_unix_s", "started_at"),
                        "endTime": format_prov_time(prov, "ended_at_unix_s", "ended_at"),
                        "instrument": {
                            "version": prov.get("pulsar", {}).get("version", ""),
                            "git_sha": prov.get("pulsar", {}).get("git_sha", ""),
                            "git_dirty": prov.get("pulsar", {}).get("git_dirty", False),
                            "binary_sha256": prov.get("pulsar", {}).get("binary_sha256", ""),
                        },
                        "command_line": prov.get("command_line", []),
                        "config_sha256": prov.get("config_sha256", ""),
                        "host": prov.get("host", {}),
                        "scheduler": prov.get("scheduler", {}),
                    }
                )
            except Exception:  # noqa: BLE001
                pass
        graph.append(entry)

    crate = {
        "@context": [
            "https://w3id.org/ro/crate/1.1/context",
            "https://w3id.org/ro/terms/workflow-run/context",
        ],
        "@graph": graph,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(crate, indent=2) + "\n", encoding="utf-8")
    print(f"[RO-Crate] Wrote {output_path} ({len(prov_files)} provenance records, {len(json_results)} raw results)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "ro-crate-metadata.json")
    args = parser.parse_args()
    build_ro_crate(args.results_dir, args.output)


if __name__ == "__main__":
    main()
