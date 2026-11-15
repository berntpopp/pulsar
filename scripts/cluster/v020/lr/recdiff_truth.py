#!/usr/bin/env python3
"""Per-read verdict for recdiff.sh rows: which arm matches the truth introns (and position) of the read.

    python3 -I recdiff_truth.py <samtools> <truth.bam> <recdiff.tsv>   -> per-row TSV + summary on stderr

Row key `QNAME|matebits` (0 single/unpaired, 64 R1, 128 R2). Verdict per arm: `introns` = same intron set
as truth, `exact` = same chrom, POS and CIGAR (with `=`/`X` folded to `M`).
"""
import re
import subprocess
import sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def introns(chrom, pos, cig):
    r, out = int(pos) - 1, []
    for n, op in CIG.findall(cig):
        n = int(n)
        if op == "N":
            out.append((chrom, r, r + n))
        if op in "MDN=X":
            r += n
    return tuple(out)


def main():
    st, truth_bam, tsv = sys.argv[1:4]
    rows = [l.rstrip("\n").split("\t") for l in open(tsv)]
    want = {r[0].split("|")[0] for r in rows}
    truth = {}
    p = subprocess.Popen([st, "view", "-F", "0x904", truth_bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        if f[0] in want:
            truth[f"{f[0]}|{int(f[1]) & 0xC0}"] = (f[2], f[3], re.sub(r"[=X]", "M", f[5]))
    p.wait()
    tally = Counter()
    for key, _, a, b in rows:
        t = truth.get(key)
        out = [key, a, b, ":".join(t) if t else "NA"]
        for arm in (a, b):
            if t is None or arm == "NA":
                v = "na"
            else:
                c, pos, cig = arm.split(":")
                v = "exact" if (c, pos, cig) == t else "introns" if introns(c, pos, cig) == introns(*t) else "wrong"
            out.append(v)
        tally[(out[4], out[5])] += 1
        print("\t".join(out))
    for (va, vb), n in sorted(tally.items()):
        print(f"A={va}\tB={vb}\t{n}", file=sys.stderr)


if __name__ == "__main__":
    main()
