"""v0.21 overhang options: junction P/R/F1 (all / novel = not in aligner.gtf / hidden-isoform recall)
with bootstrap 95% CI half-widths of a PULSAR BAM vs pulsar-sim truth (per-read accuracy: `pulsar-sim score`).
Usage: overhang_score.py <sample truth dir> <cohort dir: aligner.gtf, transcripts.gtf,
truth_hidden_transcripts.tsv> <bam> <out.json>"""
import json
import random
import re
import subprocess
import sys

sim, coh, bam, out = sys.argv[1:5]
OPS = re.compile(r"(\d+)([MIDNSHP=X])")


def introns(pos1, cigar):
    p, res = pos1 - 1, []
    for n, op in OPS.findall(cigar):
        n = int(n)
        if op == "N":
            res.append((p, p + n))
        if op in "MDN=X":
            p += n
    return tuple(res)


def gtf_introns(path, only_tx=None):
    ex = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if only_tx is None or tx in only_tx:
            ex.setdefault(tx, []).append((int(f[3]) - 1, int(f[4])))
    res = set()
    for e in ex.values():
        e.sort()
        res |= {(a[1], b[0]) for a, b in zip(e, e[1:])}
    return res


truth = {}
for line in list(open(f"{sim}/truth_junctions.tsv"))[1:]:
    f = line.split("\t")
    if int(f[11]) > 0:
        truth[(int(f[4]), int(f[5]))] = f[8]
annot = gtf_introns(f"{coh}/aligner.gtf")
hidden_tx = {l.split("\t")[0] for l in list(open(f"{coh}/truth_hidden_transcripts.tsv"))[1:]}
hidden = (gtf_introns(f"{coh}/transcripts.gtf", hidden_tx) - annot) & set(truth)

called = {}
view = subprocess.Popen(["samtools", "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
for line in view.stdout:
    f = line.split("\t", 6)
    for j in introns(int(f[3]), f[5]):
        called[j] = called.get(j, 0) + 1

def prf(items):
    tp = sum(1 for t, c in items if t and c)
    nt = sum(1 for t, _ in items if t)
    nc = sum(1 for _, c in items if c)
    p = tp / nc if nc else 0.0
    r = tp / nt if nt else 0.0
    return p, r, (2 * p * r / (p + r) if p + r else 0.0)


def boot(items, reps=200):
    rng = random.Random(1)
    vals = [prf([items[rng.randrange(len(items))] for _ in items]) for _ in range(reps)]
    hw = []
    for i in range(3):
        s = sorted(v[i] for v in vals)
        hw.append((s[int(0.975 * reps) - 1] - s[int(0.025 * reps)]) / 2)
    return hw


def classes():
    allj = set(truth) | set(called)
    novel = {j for j in allj if j not in annot}
    yield "all", [(j in truth, j in called) for j in allj]
    yield "novel", [(j in truth, j in called) for j in novel]
    yield "hidden", [(True, j in called) for j in hidden]  # recall only


res = {}
for name, items in classes():
    p, r, f1 = prf(items)
    res[name] = {"precision": p, "recall": r, "f1": f1, "ci_hw": boot(items), "n": len(items)}
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res))
