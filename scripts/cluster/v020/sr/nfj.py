#!/usr/bin/env python3
"""H7b native false junctions (rebuild of the purged h7bsum.py; definition from results/H13b_denovo.md):
a `--out-fraser` row with n_split >= 3 whose intron is not in the sample's truth_junctions.tsv, summed
over samples; non-canonical = motif not GT-AG/GC-AG on either strand (AT-AC counts as non-canonical:
this reproduces the published 945/534 and 1,048/531 on 4104958; with AT-AC canonical it gives 532/529).
    python3 -I nfj.py <align_dir> <h7b_sim_dir>   (samples from <sim>/cohort/samples.tsv)"""
import subprocess
import sys

SAM = "/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools"
FA = "/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/GRCh38.fa"
CANON = {"GTAG", "GCAG", "CTAC", "CTGC"}


def motif(keys):
    regs = [r for c, s, e in keys for r in (f"{c}:{s+1}-{s+2}", f"{c}:{e-1}-{e}")]
    seqs = []
    for i in range(0, len(regs), 2000):
        txt = subprocess.run([SAM, "faidx", FA] + regs[i:i + 2000], capture_output=True, text=True, check=True).stdout
        seqs += [b.split("\n", 1)[1].replace("\n", "").upper() for b in txt.split(">")[1:]]
    assert len(seqs) == len(regs), "faidx returned fewer sequences than requested"
    return {k: a + b for k, a, b in zip(keys, seqs[0::2], seqs[1::2])}


def tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(hdr, line.rstrip("\n").split("\t")))


def main():
    ad, sim = sys.argv[1], sys.argv[2]
    samples = [r["sample_id"] for r in tsv(f"{sim}/cohort/samples.tsv")]
    per = {}
    for s in samples:
        truth = {(r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"])) for r in tsv(f"{sim}/{s}/truth_junctions.tsv")}
        keys = set()
        for r in tsv(f"{ad}/{s}.fraser.tsv"):
            a, b = int(r["donor_0b"]), int(r["acceptor_0b"])
            k = (r["chrom"], min(a, b), max(a, b))
            if int(r["n_split"]) >= 3 and k not in truth:
                keys.add(k)
        per[s] = keys
    mot = motif(sorted(set().union(*per.values())))
    print("sample\tfalse3\tnc3")
    tot = [0, 0]
    for s in samples:
        keys = per[s]
        row = [len(keys), sum(mot[k] not in CANON for k in keys)]
        tot = [x + y for x, y in zip(tot, row)]
        print(s + "\t" + "\t".join(map(str, row)))
    print("TOTAL\t" + "\t".join(map(str, tot)))


main()
