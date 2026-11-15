#!/usr/bin/env python3
"""H13b summary: novel read-junctions found / truth and false novel junctions per tag and simulator.

    python3 -I h13sum.py <out_root> <tag>...      (out_root/<tag>/<sim>/score.json from h13b_job.sh)
"""
import json
import os
import sys

SIMS = ("pulsar", "rsem", "flux")


def main():
    root, tags = sys.argv[1], sys.argv[2:]
    print("| tag | " + " | ".join(f"{s} novel found/truth; false" for s in SIMS) + " | annot. read-jx recall / precision / map F1 (" + "/".join(SIMS) + ") |")
    print("|---|" + "---|" * (len(SIMS) + 1))
    for t in tags:
        cells, extra = [], []
        for s in SIMS:
            p = os.path.join(root, t, s, "score.json")
            if not os.path.exists(p):
                cells.append("-")
                continue
            d = json.load(open(p))
            n, f = d["novel_truth_read_jx"], d["novel_read_jx_found"]
            cells.append(f"{f}/{n} ({f / max(1, n):.3f}); {d['novel_aln_junctions_false']}")
            extra.append(f"{s} {d['annotated_read_jx_recall']:.4f}/{d['read_jx_precision']:.4f}/{d['map_f1']:.4f}")
        print(f"| {t} | " + " | ".join(cells) + " | " + "; ".join(extra) + " |")


if __name__ == "__main__":
    main()
