"""0.5 s per-thread CPU sampler. Usage: sampler.py <pid> <out.tl.tsv>

Each row: t (s since start), live threads, busy cores (process utime+stime delta / interval, includes exited
threads), threads with > 50 % of the interval on CPU.
"""

import os
import sys
import time

TCK = os.sysconf("SC_CLK_TCK")
DT = 0.5


def ticks(path):
    with open(path) as f:
        fields = f.read().rsplit(")", 1)[1].split()
    return int(fields[11]) + int(fields[12])  # utime, stime (fields 14, 15 of stat)


def snapshot(pid):
    per = {}
    for tid in os.listdir(f"/proc/{pid}/task"):
        try:
            per[tid] = ticks(f"/proc/{pid}/task/{tid}/stat")
        except (FileNotFoundError, ProcessLookupError, IndexError):
            pass
    return ticks(f"/proc/{pid}/stat"), per


def main():
    pid, out = int(sys.argv[1]), sys.argv[2]
    t0 = time.monotonic()
    with open(out, "w") as f:
        f.write("t\tthreads\tbusy_cores\tbusy_threads\n")
        try:
            prev_tot, prev = snapshot(pid)
            while True:
                time.sleep(DT)
                tot, cur = snapshot(pid)
                busy = sum(1 for k, v in cur.items() if v - prev.get(k, v) > 0.5 * DT * TCK)
                f.write(f"{time.monotonic() - t0:.2f}\t{len(cur)}\t{(tot - prev_tot) / TCK / DT:.2f}\t{busy}\n")
                prev_tot, prev = tot, cur
        except (FileNotFoundError, ProcessLookupError):
            pass  # process exited


if __name__ == "__main__":
    main()
