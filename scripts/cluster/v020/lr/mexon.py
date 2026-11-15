#!/usr/bin/env python3
"""Middle-exon recall (v0.19.1 #355 definition, rebuilt from results/v0.19.1_integration.md).

    python3 -I mexon.py <samtools> <truth.bam> <aln.bam>...   -> one JSON line per BAM

A truth middle exon is the reference block between two `N` ops of the read's primary truth CIGAR; its
length is the reference span of that block. It is recalled when the read's primary alignment, on the
same chromosome, has both flanking introns exactly. Bins: 1-9, 10-19, 20-49 bp.
"""
import json
import re
import subprocess
import sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
BINS = ((1, 9), (10, 19), (20, 49))


def primaries(samtools, bam):
    p = subprocess.Popen([samtools, "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        yield f[0], f[2], int(f[3]) - 1, f[5]
    if p.wait():
        raise SystemExit(f"samtools failed on {bam}")


def blocks(pos, cigar):
    """[(intron_start, intron_end)] and [(left intron, right intron, middle-exon length)]."""
    introns, mids, ref, span = [], [], pos, 0
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op == "N":
            introns.append((ref, ref + n))
            if len(introns) > 1:
                mids.append((introns[-2], introns[-1], span))
            span = 0
        elif op in "MD=X":
            span += n
        if op in "MDN=X":
            ref += n
    return introns, mids


def binname(n):
    return next((f"{a}-{b}" for a, b in BINS if a <= n <= b), None)


def main():
    samtools, truth_bam, alns = sys.argv[1], sys.argv[2], sys.argv[3:]
    truth = {}
    for q, c, pos, cig in primaries(samtools, truth_bam):
        mids = [(l, r, binname(n)) for l, r, n in blocks(pos, cig)[1] if binname(n)]
        if mids:
            truth[q] = (c, mids)
    for bam in alns:
        tot, hit = dict.fromkeys(f"{a}-{b}" for a, b in BINS), {}
        tot = {k: 0 for k in tot}
        hit = {k: 0 for k in tot}
        seen = {}
        for q, c, pos, cig in primaries(samtools, bam):
            if q in truth and truth[q][0] == c:
                seen[q] = set(blocks(pos, cig)[0])
        for q, (c, mids) in truth.items():
            got = seen.get(q, set())
            for l, r, b in mids:
                tot[b] += 1
                hit[b] += l in got and r in got
        print(json.dumps({"bam": bam, **{b: {"n": tot[b], "hit": hit[b], "recall": hit[b] / tot[b] if tot[b] else None}
                                          for b in tot}}))


def selftest():
    i, m = blocks(100, "10M100N15M1D4M200N20M50N5M")
    assert i == [(110, 210), (230, 430), (450, 500)], i
    assert m == [((110, 210), (230, 430), 20), ((230, 430), (450, 500), 20)], m
    assert binname(9) == "1-9" and binname(19) == "10-19" and binname(50) is None


if __name__ == "__main__":
    selftest()
    main()
