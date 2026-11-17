"""Classify the genotyper's 0/1 SNVs on HG002 RNA by the --ase-from-calls editing rules and score each class
against GIAB v4.2.1 (inside the high-confidence BED): truth het / truth hom-alt / not in truth (hom-ref)."""
import bisect
import gzip
import sys
from collections import Counter, defaultdict
import pysam

B = "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/sim/sr/sim/cohort"
H = "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/pulsar_h9/data/raw/h9_large"
fa = pysam.FastaFile(f"{B}/reference.fa")
ex = defaultdict(list)
for l in open(f"{B}/aligner.gtf"):
    f = l.split("\t")
    if len(f) > 8 and f[2] == "exon":
        ex[f[0]].append((int(f[3]) - 1, int(f[4]), f[6]))
idx = {}
for c, v in ex.items():
    v.sort()
    mx, run = [], 0
    for s, e, _ in v:
        run = max(run, e)
        mx.append(run)
    idx[c] = (v, [s for s, _, _ in v], mx)


def strands(c, p0):
    if c not in idx:
        return set()
    v, st, mx = idx[c]
    i, out = bisect.bisect_right(st, p0) - 1, set()
    while i >= 0 and mx[i] > p0:
        if v[i][0] <= p0 < v[i][1]:
            out.add(v[i][2])
        i -= 1
    return out


hc = defaultdict(list)
for l in open(f"{H}/HG002_GRCh38_v4.2.1_highconf.bed"):
    f = l.split("\t")
    hc[f[0]].append((int(f[1]), int(f[2])))
hcs = {c: ([s for s, _ in v], [e for _, e in v]) for c, v in hc.items()}


def in_hc(c, p0):
    if c not in hcs:
        return False
    s, e = hcs[c]
    i = bisect.bisect_right(s, p0) - 1
    return i >= 0 and p0 < e[i]


calls = []
for l in open(sys.argv[1]):
    if l[0] == "#":
        continue
    f = l.rstrip("\n").split("\t")
    if f[9].split(":")[0] != "0/1" or len(f[3]) != 1 or len(f[4]) != 1:
        continue
    calls.append((f[0], int(f[1]), f[3].upper(), f[4].upper()))
want = {(c, p) for c, p, _, _ in calls}
truth = {}
with gzip.open(f"{H}/HG002_GRCh38_v4.2.1.vcf.gz", "rt") as fh:
    for l in fh:
        if l[0] == "#":
            continue
        f = l.split("\t", 10)
        k = (f[0], int(f[1]))
        if k in want:
            g = f[9].split(":")[0].replace("|", "/")
            truth[k] = "het" if g in ("0/1", "1/0") else ("hom_alt" if g == "1/1" else g)
tab = Counter()
for c, p, r, a in calls:
    if not in_hc(c, p - 1):
        continue
    ctx = fa.fetch(c, p - 2, p + 1).upper()
    st = strands(c, p - 1)
    prev, nxt = ctx[0], ctx[2]
    w = lambda b: b in "AT"
    if (r, a) == ("A", "G"):
        safe = "-"
    elif (r, a) == ("T", "C"):
        safe = "+"
    elif (r, a) == ("C", "T") and w(prev) and nxt == "A":
        safe = "-"
    elif (r, a) == ("G", "A") and w(nxt) and prev == "T":
        safe = "+"
    else:
        safe = None
    rule = "ADAR" if (r, a) in (("A", "G"), ("T", "C")) else ("APOBEC1-WCA" if safe else (
        "C>T/G>A non-WCA" if (r, a) in (("C", "T"), ("G", "A")) else "other SNV"))
    dropped = safe is not None and (not st or any(s != safe for s in st))
    tab[(rule, "dropped" if dropped else "kept", truth.get((c, p), "not_in_truth"))] += 1
print("rule\tfate\tgiab\tn   (HG002 GM24385 RNA, 200k pairs, genotyper 0/1 SNVs inside the GIAB high-conf BED)")
for k in sorted(tab):
    print("\t".join(k) + "\t" + str(tab[k]))
