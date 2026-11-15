#!/usr/bin/env python3
"""Fragments whose primary mates carry junction J in the old BAM but not in the new one, with old/new
records and the simulator truth.   python3 -I lost.py <old.bam> <new.bam> <sim_sample_dir> <chrom:s0-e0> <out.tsv>
J = intron [s0, e0) 0-based (truth_junctions.tsv intron_start_0b/intron_end_0b)."""
import re, subprocess, sys
SAM = "/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools"
CIG = re.compile(r"(\d+)([MIDNSHP=X])")

def introns(pos0, cigar):
    out = []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op == "N":
            out.append((pos0, pos0 + n))
        if op in "MDN=X":
            pos0 += n
    return out

def scan(bam, chrom, want, names=None):
    """names: set -> collect records of these names; else return names that carry want."""
    hit, recs = set(), {}
    p = subprocess.Popen([SAM, "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 12)
        if names is not None:
            if f[0] in names:
                recs.setdefault(f[0], []).append("|".join([f[1], f[2], f[3], f[4], f[5]] + [t for t in f[11].split("\t") if t[:2] in ("NM", "NH", "AS")]))
            continue
        if f[2] == chrom and want in introns(int(f[3]) - 1, f[5]):
            hit.add(f[0])
    p.wait()
    return recs if names is not None else hit

def main():
    old, new, sim, j, out = sys.argv[1:6]
    chrom, rng = j.split(":"); s, e = map(int, rng.split("-")); want = (s, e)
    ho, hn = scan(old, chrom, want), scan(new, chrom, want)
    lost, gained = sorted(ho - hn), sorted(hn - ho)
    names = set(lost) | set(gained)
    ro, rn = scan(old, chrom, want, names), scan(new, chrom, want, names)
    truth = {}
    with open(f"{sim}/truth_reads.tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            q = line.split("\t", 1)[0]
            if q in names:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                truth[q] = f"{r['chrom']}:{r['r1_pos_0b']}:{r['r1_cigar']}|{r['r2_pos_0b']}:{r['r2_cigar']}|{r['tx_id']}|{r['event_kind']}"
    with open(out, "w") as fh:
        fh.write(f"# {j} old={len(ho)} new={len(hn)} lost={len(lost)} gained={len(gained)}\n")
        fh.write("status\tqname\ttruth\told\tnew\n")
        for st, ns in (("lost", lost), ("gained", gained)):
            for q in ns:
                fh.write(f"{st}\t{q}\t{truth.get(q)}\t{' ; '.join(ro.get(q, []))}\t{' ; '.join(rn.get(q, []))}\n")
    print(open(out).readline().strip())

main()
