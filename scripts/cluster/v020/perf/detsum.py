"""Determinism table from det.tsv. Usage: detsum.py <runs_dir>/det.tsv

Per dataset, build and output kind: distinct md5s (8-char prefix) with the runs that carry each, plus n (records/lines).
A build is deterministic when every kind has exactly one md5 over all its runs.
"""

import re
import sys
from collections import defaultdict
from pathlib import Path

rows = [ln.split("\t") for ln in Path(sys.argv[1]).read_text().splitlines()[1:]]
groups = defaultdict(lambda: defaultdict(list))
for f, md5, n, hdr in rows:
    p = Path(f)
    m = re.match(r"(.+)\.(t\d+\.r\d+)\.(.+)$", p.name)
    tag, run, kind = m[1], m[2], m[3]
    key = md5[:8] + (f" hdr {hdr[:8]}" if hdr != "-" else "")
    groups[(p.parent.name, tag, kind)][(key, n)].append(run)
ok = True
for (ds, tag, kind), by in sorted(groups.items()):
    ok &= len(by) == 1
    cells = "; ".join(f"`{k}…` (n = {int(n):,}) x{len(r)} [{', '.join(sorted(r))}]" for (k, n), r in by.items())
    print(f"| {ds} | {tag} | {kind} | {'identical' if len(by) == 1 else 'DIFFERS'} | {cells} |")
print("ALL DETERMINISTIC" if ok else "NON-DETERMINISM FOUND")
