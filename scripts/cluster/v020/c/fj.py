#!/usr/bin/env python3
"""H7b BAM false junctions + pseudoexon junction fragments (primary, mapped, non-supplementary).
    python3 -I fj.py <bam_dir> <h7b_sim_dir> [samples...]   (default CTRL_01 CASE_01..04)
False junction = distinct BAM intron absent from the sample's truth_junctions.tsv, with >= 3
fragments (also printed: >= 3 reads); non-canonical = motif not GT-AG/GC-AG/AT-AC on either strand."""
import re, subprocess, sys
from collections import defaultdict
SAM = "/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools"
FA = "/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/GRCh38.fa"
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
CANON = {"GTAG", "GCAG", "ATAC", "CTAC", "CTGC", "GTAT"}

def motif(keys):
    """{(c,s,e): 'XXYY'} via one faidx call for donor+acceptor dinucleotides."""
    regs = []
    for c, s, e in keys:
        regs += [f"{c}:{s+1}-{s+2}", f"{c}:{e-1}-{e}"]
    out, seqs = {}, []
    for i in range(0, len(regs), 2000):
        txt = subprocess.run([SAM, "faidx", FA] + regs[i:i+2000], capture_output=True, text=True).stdout
        seqs += [b.split("\n", 1)[1].replace("\n", "").upper() for b in txt.split(">")[1:]]
    for k, (a, b) in zip(keys, zip(seqs[0::2], seqs[1::2])):
        out[k] = a + b
    return out

def main():
    bd, sim = sys.argv[1], sys.argv[2]
    samples = sys.argv[3:] or ["CTRL_01", "CASE_01", "CASE_02", "CASE_03", "CASE_04"]
    tot = defaultdict(int)
    print("sample\tfalse_frag3\tnc_frag3\tfalse_read3\tnc_read3\tpe_frags")
    for s in samples:
        truth, pe = set(), []
        with open(f"{sim}/{s}/truth_junctions.tsv") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                k = (r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"]))
                truth.add(k)
                if r["event_kind"] == "cryptic_pseudoexon":
                    pe.append(k)
        frags, reads = defaultdict(set), defaultdict(int)
        p = subprocess.Popen([SAM, "view", "-@2", "-F", "0x904", f"{bd}/{s}.bam"], stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            f = line.split("\t", 6)
            if "N" not in f[5]:
                continue
            pos = int(f[3]) - 1
            for n, op in CIG.findall(f[5]):
                n = int(n)
                if op == "N":
                    k = (f[2], pos, pos + n); frags[k].add(f[0]); reads[k] += 1
                if op in "MDN=X":
                    pos += n
        p.wait()
        fr3 = [k for k, v in frags.items() if k not in truth and len(v) >= 3]
        rd3 = [k for k, v in reads.items() if k not in truth and v >= 3]
        mot = motif(sorted(set(fr3) | set(rd3)))
        row = [len(fr3), sum(mot[k] not in CANON for k in fr3), len(rd3), sum(mot[k] not in CANON for k in rd3)]
        pes = ",".join(f"{k[0]}:{k[1]}-{k[2]}={len(frags.get(k, ()))}" for k in pe)
        for i, v in enumerate(row):
            tot[i] += v
        print(s + "\t" + "\t".join(map(str, row)) + "\t" + pes, flush=True)
        with open(f"{bd}/{s}.falsejx.tsv", "w") as fh:
            for k in sorted(fr3):
                fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{mot[k]}\t{len(frags[k])}\n")
    print("TOTAL\t" + "\t".join(str(tot[i]) for i in range(4)))

main()
