#!/usr/bin/env python3
"""H10 table (v0.19.1 columns) for h10/<ds>/<tag>.{alignment.json,time,body.md5}.

    python3 -I h10_table.py <lr_dir> <tag>...
"""
import json
import re
import sys
from pathlib import Path

COLS = ("mapping_f1", "base_cigar_accuracy", "read_junction_recall_0bp", "read_junction_precision_0bp",
        "junction_f1_0bp", "cigar_indel_recall")


def tm(p):
    t = p.read_text()
    g = lambda k: float(re.search(re.escape(k) + r": (\S+)", t).group(1))
    return (g("User time (seconds)") + g("System time (seconds)")) / 3600, g("Maximum resident set size (kbytes)") / 2**20, t.split("\n", 1)[0]


def main():
    lr, tags = Path(sys.argv[1]), sys.argv[2:]
    print("| dataset | tool | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall | CPU-h | peak RSS GiB | SAM body md5 | host |")
    print("|---" * 12 + "|")
    for ds in ("ont_drna", "ont_cdna", "hifi"):
        for t in tags:
            b = lr / "h10" / ds / t
            a = json.loads(b.with_suffix(".alignment.json").read_text())
            cpu, rss, host = tm(b.with_suffix(".time"))
            md5 = b.with_suffix(".body.md5").read_text().split()[0]
            print(f"| `{ds}` | {t} | " + " | ".join(f"{a[c]:.4f}" for c in COLS) + f" | {cpu:.3f} | {rss:.1f} | `{md5[:8]}` | {host} |")


if __name__ == "__main__":
    main()
