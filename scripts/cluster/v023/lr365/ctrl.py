"""#365 ablation control: spliced truth reads (6 samples), <= 6000 per gene class (absent from / in aligner.gtf),
sorted id, even stride; first truth intron per read.   ctrl.py <plat> <outdir>  -> <plat>.ctrl.fq, <plat>.ctrl.truth.tsv"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import place as P  # noqa: E402

L, B = P.L, P.B
SAMPLES = ["CASE_01", "CASE_02", "CASE_03", "CTRL_01", "CTRL_02", "CTRL_03"]
N = 6000

plat, out = sys.argv[1], Path(sys.argv[2])
sim = B / f"sim/{plat}/sim"
ann = {L.gid(l.split('gene_id "')[1].split('"')[0]) for l in open(sim / "cohort/aligner.gtf") if "\texon\t" in l}
cls = {"0": [], "1": []}
for s in SAMPLES:
    with open(sim / s / "truth_reads.tsv") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 10)
            if "N" in f[9]:
                cls["0" if L.gid(f[2]) in ann else "1"].append((f[0], f[4], f[8], f[9]))
keep = {}
for ab, rows in cls.items():
    rows.sort()
    for r in rows[:: max(1, -(-len(rows) // N))]:
        keep[r[0]] = (ab, *r[1:])
seqs = {}
for s in SAMPLES:
    fq = sim / s / "R1.fq.gz"
    with gzip.open(fq, "rt") if fq.exists() else open(sim / s / "R1.fq") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                q = line[1:].split()[0]
            elif i % 4 == 1 and q in keep:
                seqs[q] = line.strip()
with open(out / f"{plat}.ctrl.fq", "w") as fq, open(out / f"{plat}.ctrl.truth.tsv", "w") as tt:
    for q in sorted(keep):
        ab, c, pos, cig = keep[q]
        a, b = L.cigar_introns(int(pos), cig)[0]
        fq.write(f"@{q}\n{seqs[q]}\n+\n{'I' * len(seqs[q])}\n")
        tt.write("\t".join([q, c, str(a), str(b), ab, pos, cig]) + "\n")
print(plat, {k: min(len(v), N) for k, v in cls.items()}, len(seqs))
