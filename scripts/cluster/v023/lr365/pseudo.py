"""#365: for reads placed on a processed pseudogene, is that pseudogene in aligner.gtf, is the placement spliced,
and what are MAPQ / NM?   pseudo.py <plat> <outdir>   (reads <outdir>/<plat>.class.tsv, <plat>.v023final.sam)"""
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import place as P  # noqa: E402

plat, out = sys.argv[1], Path(sys.argv[2])
sel = {l.split("\t")[0] for l in open(out / f"{plat}.class.tsv") if "processed pseudogene" in l and "gene absent" in l}
by, bio, ann = P.genes(plat)
tab, mq, nm = Counter(), Counter(), []
for l in open(out / f"{plat}.v023final.sam"):
    f = l.split("\t")
    if l[0] == "@" or f[0] not in sel or int(f[1]) & 0x900:
        continue
    pos, cig = int(f[3]) - 1, f[5]
    end = P.blocks_end(pos, cig)
    pg = {g for k in range(pos >> 16, (end >> 16) + 1) for s, e, g in by.get((f[2], k), [])
          if s < end and pos < e and any("processed_pseudogene" in t for t in bio[g])}
    tab[("pseudogene in aligner.gtf" if any(g in ann for g in pg) else "pseudogene hidden",
         "spliced" if "N" in cig else "unspliced")] += 1
    mq["MAPQ>=1" if int(f[4]) >= 1 else "MAPQ0"] += 1
    nm += [int(t[5:]) for t in f[11:] if t.startswith("NM:i:")]
nm.sort()
print(plat, len(sel), dict(tab), dict(mq), "NM median", nm[len(nm) // 2] if nm else "-")
