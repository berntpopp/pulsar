#!/usr/bin/env python3
"""CPU timeline from prof.sh's threads.txt. Usage: prof_summary.py <out dir> [bin seconds]

Prints per-bin busy cores (all threads), the main thread's share (tid == pid), the busiest
non-main thread and the number of threads > 50 % busy, so serial phases stand out."""
import collections
import sys

out, step = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
pids = [l.split()[1] for l in open(f"{out}/time.log") if l.startswith("pid ")]
ticks = collections.defaultdict(dict)  # t -> tid -> ticks
for line in open(f"{out}/threads.txt"):
    t, tid, tk = line.split()
    ticks[float(t)][tid] = int(tk)
ts = sorted(ticks)
pid = pids[0] if pids else min(ticks[ts[0]], key=int)  # still running: main thread is the lowest tid
prev_t, prev = ts[0], ticks[ts[0]]
bins = collections.OrderedDict()
for t in ts[1:]:
    cur, dt = ticks[t], t - prev_t
    d = {tid: (cur[tid] - prev.get(tid, 0)) / 100.0 for tid in cur}
    b = bins.setdefault(int(t // step), collections.Counter())
    b["dt"] += dt
    for tid, v in d.items():
        b[tid] += v
    prev_t, prev = t, cur
print(f"{'t0':>6} {'cores':>6} {'main':>5} {'top':>5} {'n>50%':>5}")
for k, b in bins.items():
    dt = b.pop("dt")
    if dt <= 0:
        continue
    cores = sum(b.values()) / dt
    main = b.get(pid, 0.0) / dt
    others = sorted((v / dt for tid, v in b.items() if tid != pid), reverse=True)
    busy = sum(1 for v in b.values() if v / dt > 0.5)
    print(f"{k * step:6.0f} {cores:6.2f} {main:5.2f} {others[0] if others else 0:5.2f} {busy:5d}")
