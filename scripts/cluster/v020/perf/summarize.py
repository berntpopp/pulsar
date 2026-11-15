"""Timing table from tjob.sh runs. Usage: summarize.py <runs_dir> [out.json]

Per (dataset, tag, threads): n, median wall, per-run walls, mean CPU-h (user+sys), mean avg busy cores
((user+sys)/wall), median busy (steady) = median over all 0.5 s samples with busy_cores >= 1.5
(multithreaded phases only), max peak RSS (GiB), hosts.
"""

import json
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path


def parse_time(p):
    t = p.read_text()
    g = lambda k: re.search(rf"{k}: (.+)", t).group(1).strip()  # noqa: E731
    parts = [float(x) for x in g(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\)").split(":")]
    wall = sum(v * 60 ** i for i, v in enumerate(reversed(parts)))
    cpu = float(g("User time \\(seconds\\)")) + float(g("System time \\(seconds\\)"))
    return wall, cpu, int(g(r"Maximum resident set size \(kbytes\)")) / 1024**2, int(g("Exit status"))


def steady(tl):
    rows = [ln.split("\t") for ln in tl.read_text().splitlines()[1:]]
    return [float(r[2]) for r in rows if len(r) == 4 and float(r[2]) >= 1.5]


def main():
    root = Path(sys.argv[1])
    groups = defaultdict(list)
    for tf in sorted(root.glob("*/*.time")):
        m = re.match(r"(.+)\.t(\d+)\.r(\d+)\.time$", tf.name)
        wall, cpu, rss, rc = parse_time(tf)
        host = tf.with_suffix(".host").read_text().split("\n", 1)[0]
        samples = steady(tf.with_suffix(".tl.tsv"))
        groups[(tf.parent.name, m[1], int(m[2]))].append(
            dict(rep=int(m[3]), wall=wall, cpu=cpu, rss=rss, rc=rc, host=host, samples=samples)
        )
    out = []
    print("| dataset | build | threads | n | wall s (median) | per-run wall s | CPU-h | avg busy | median busy (steady) | peak RSS GiB | hosts |")
    print("|---|---|---:|---:|---:|---|---:|---:|---:|---:|---|")
    for (ds, tag, thr), runs in sorted(groups.items(), key=lambda kv: (kv[0][0], -kv[0][2], kv[0][1])):
        runs.sort(key=lambda r: r["rep"])
        row = dict(
            dataset=ds, build=tag, threads=thr, n=len(runs),
            wall_median=st.median(r["wall"] for r in runs), walls=[r["wall"] for r in runs],
            cpu_h=st.mean(r["cpu"] for r in runs) / 3600, avg_busy=st.mean(r["cpu"] / r["wall"] for r in runs),
            steady_busy=st.median([s for r in runs for s in r["samples"]] or [0]),
            rss_gib=max(r["rss"] for r in runs), rcs=[r["rc"] for r in runs], hosts=sorted({r["host"] for r in runs}),
        )
        out.append(row)
        walls = ", ".join(f"{w:.1f}" for w in row["walls"]) if len(runs) > 1 else ""
        print(f"| {ds} | {tag} | {thr} | {row['n']} | {row['wall_median']:.1f} | {walls} | {row['cpu_h']:.3f} | "
              f"{row['avg_busy']:.1f} | {row['steady_busy']:.1f} | {row['rss_gib']:.1f} | {','.join(row['hosts'])} |")
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
