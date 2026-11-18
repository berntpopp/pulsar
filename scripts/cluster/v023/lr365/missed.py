"""#365 measure-first: hidden truth junctions missed by a PULSAR arm (0 bp), split by gene in/absent from aligner.gtf;
write up to 3 supporting truth reads per missed junction for lr_seed_diag.
  missed.py select <plat> <cache_dir> <outdir>   -> <outdir>/<plat>.missed.tsv, <plat>.reads.tsv
  missed.py table <plat> <outdir> <diag.tsv>     -> markdown row(s)
"""
import gzip
import json
import multiprocessing as mp
import sys
from collections import defaultdict
from pathlib import Path

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
sys.path.insert(0, str(B / "scripts/score"))
import b7lib as L  # noqa: E402

G = {}
MAXR = 3


def introns(pos, cig):
    p, out = int(pos), []
    for k, op in L.CIGAR.findall(cig):
        k = int(k)
        if op == "N":
            out.append((p, p + k))
        if op in "MDN=X":
            p += k
    return out


def sample(s):
    sim, ann, absent = G["sim"], G["ann"], G["absent"]
    truth, hid = defaultdict(int), {}
    for r in L.read_tsv(sim / s / "truth_junctions.tsv"):
        k = (r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"]))
        truth[k] += int(r["read_count"])
        hid[k] = hid.get(k, False) or r["is_annotated"].lower() == "true"
    hidden = {k for k, v in truth.items() if v > 0 and hid[k] and k not in ann}
    called = {(c, a, b) for c, a, b, _ in json.load(open(G["cache"] / f"jx.pulsar.{s}.json"))}
    miss = {k for k in hidden if k not in called}
    reads, need = {}, defaultdict(int)
    with open(sim / s / "truth_reads.tsv") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 10)
            if "N" not in f[9]:
                continue
            for a, b in introns(f[8], f[9]):
                k = (f[4], a, b)
                if k in miss and need[k] < MAXR:
                    need[k] += 1
                    reads[f[0]] = (f[4], f[8], f[9])
                    break
    seqs = {}
    fq = sim / s / "R1.fq.gz"
    with gzip.open(fq, "rt") if fq.exists() else open(sim / s / "R1.fq") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                q = line[1:].split()[0]
            elif i % 4 == 1 and q in reads:
                seqs[q] = line.strip()
    rows = [[s, *k, int(k in absent)] for k in sorted(miss)]
    rd = [[q, seqs[q], *reads[q]] for q in sorted(reads) if q in seqs]
    return len(hidden), [sum(k in absent for k in hidden)], rows, rd


def select(plat, cache, out):
    sim = B / f"sim/{plat}/sim"
    co = sim / "cohort"
    agenes = {L.gid(l.split('gene_id "')[1].split('"')[0]) for l in open(co / "aligner.gtf") if "\texon\t" in l}
    full, gl = L.Gtf(co / "transcripts.gtf"), {}
    for l in open(co / "transcripts.gtf"):
        if "\texon\t" in l:
            gl[l.split('transcript_id "')[1].split('"')[0]] = L.gid(l.split('gene_id "')[1].split('"')[0])
    absent = set()
    for t, (c, ch) in full.chains.items():
        if gl[t] not in agenes:
            absent.update((c, a, b) for a, b in ch)
    G.update(sim=sim, ann=L.Gtf(co / "aligner.gtf").introns, absent=absent, cache=Path(cache))
    samples = [r["sample_id"] for r in L.read_tsv(co / "samples.tsv")]
    with mp.get_context("fork").Pool(8) as pool:
        res = pool.map(sample, samples, chunksize=1)
    out = Path(out)
    n, na = sum(r[0] for r in res), sum(r[1][0] for r in res)
    with open(out / f"{plat}.missed.tsv", "w") as fh:
        fh.write(f"#hidden_total\t{n}\thidden_absent_gene\t{na}\n")
        for r in res:
            fh.writelines("\t".join(map(str, x)) + "\n" for x in r[2])
    with open(out / f"{plat}.reads.tsv", "w") as fh:
        for r in res:
            fh.writelines("\t".join(map(str, x)) + "\n" for x in r[3])


def table(plat, out, diag):
    out = Path(out)
    lines = open(out / f"{plat}.missed.tsv").read().splitlines()
    h = lines[0].split("\t")
    n, na = int(h[1]), int(h[3])
    # per (chrom,a,b): best evidence over its reads: 0 none at locus, 1 locus seeded but a flank unseeded, 2 both flanks
    best, noisy = defaultdict(lambda: -1), defaultdict(int)
    for l in open(diag):
        f = l.rstrip("\n").split("\t")
        k = (f[0].split(":")[0], f[1], int(f[2]), int(f[3]))
        lp, ld = int(f[5]), int(f[6])
        lfp, rfp, lfd, rfd = map(int, f[7:11])
        # seeds the production path can use: primary+rescue always; dense only on annotated exons (counted as-is)
        use_d = f[4] == "1"
        loc = lp + (ld if use_d else 0)
        fl = (lfp + (lfd if use_d else 0) > 0) and (rfp + (rfd if use_d else 0) > 0)
        best[k] = max(best[k], 0 if loc == 0 else (2 if fl else 1))
        noisy[k] |= use_d
    rows = defaultdict(lambda: [0, 0, 0, 0, 0])
    for l in lines[1:]:
        f = l.split("\t")
        k = (f[0], f[1], int(f[2]), int(f[3]))
        g = "gene absent" if int(f[4]) else "gene annotated"
        t = rows[g]
        t[0] += 1
        t[{-1: 4, 0: 1, 1: 2, 2: 3}[best[k]]] += 1
    nann = n - na
    print(f"| {plat} | hidden {n} (gene absent {na}, annotated {nann}) |")
    print("| gene | truth hidden | missed | no seed at locus | locus seeded, a flank unseeded | both flanks seeded, not called | no read |")
    print("|---|---|---|---|---|---|---|")
    for g, tot in (("gene absent", na), ("gene annotated", nann)):
        t = rows[g]
        print(f"| {g} | {tot} | {t[0]} | {t[1]} | {t[2]} | {t[3]} | {t[4]} |")


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select(*sys.argv[2:5])
    else:
        table(*sys.argv[2:5])
