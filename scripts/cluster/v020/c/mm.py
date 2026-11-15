#!/usr/bin/env python3
"""Per-CIGAR-segment mismatches of truth records vs GRCh38.  python3 -I mm.py <truth.sam>..."""
import re, subprocess, sys
SAM = "/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools"
FA = "/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/GRCh38.fa"
def ref(c, s, e):
    out = subprocess.run([SAM, "faidx", FA, f"{c}:{s+1}-{e}"], capture_output=True, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()
for path in sys.argv[1:]:
    for line in open(path):
        f = line.split("\t"); pos = int(f[3]) - 1; seq = f[9]; r = 0; segs = []
        for n, op in re.findall(r"(\d+)([MIDNS])", f[5]):
            n = int(n)
            if op == "M":
                g = ref(f[2], pos, pos + n)
                mm = [r + i for i in range(n) if g[i] != seq[r + i]]
                segs.append(f"{n}M:mm@{mm}"); pos += n; r += n
            elif op == "N":
                segs.append(f"{n}N[{ref(f[2], pos, pos+2)}..{ref(f[2], pos+n-2, pos+n)}]"); pos += n
            elif op in "IS": r += n; segs.append(f"{n}{op}")
            else: pos += n; segs.append(f"{n}D")
        print(f[0], f[1], f[2], f[3], " ".join(segs))
