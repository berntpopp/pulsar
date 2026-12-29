"""Print a `pulsar smoke --output` JSON with its timing/throughput fields removed, keys sorted.

Usage: python3 -I smoke_norm.py <smoke_<stem>.json>. A key is a timing field when its name matches
TIMING (wall/CPU time, rates, speedups, RSS); everything else must match exactly between releases.
The top-level `gate_passed` and `scale` are left out too: the verdict includes timing gates, and
binaries before v0.25 do not write them.
"""

import json
import re
import sys

TIMING = re.compile(
    r"(^|_)(ms|s|ns|us|sec|secs|seconds|wall|time|elapsed|rss|mib|mb|gb)(_|$)"
    r"|per_s|per_sec|speedup|mkeys|mprobes|mreads|throughput|gbps|mbps|reads_per|frags_per|fragments_per",
    re.I,
)


def strip(v):
    if isinstance(v, dict):
        return {k: strip(x) for k, x in v.items() if not TIMING.search(k)}
    if isinstance(v, list):
        return [strip(x) for x in v]
    return v


assert strip({"wall_s": 1, "a_ms": 2, "n": 3, "speedup_x": 4, "seed_ms_x": 5}) == {"n": 3}
with open(sys.argv[1], encoding="utf-8") as fh:
    doc = {k: v for k, v in json.load(fh).items() if k not in ("gate_passed", "scale")}
    print(json.dumps(strip(doc), indent=1, sort_keys=True))
