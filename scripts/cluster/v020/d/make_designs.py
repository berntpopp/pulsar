#!/usr/bin/env python3
"""H7c splice-screen designs (seed 362): all 15 CASE samples (truth carriers) are always reported."""
import random
import sys
from pathlib import Path

sim, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
samples = [l.split("\t")[0] for l in (sim / "cohort/samples.tsv").read_text().splitlines()[1:]]
cases = [s for s in samples if s.startswith("CASE_")]
ctrls = [s for s in samples if not s.startswith("CASE_")]
rng = random.Random(362)
shuf = ctrls[:]
rng.shuffle(shuf)
designs = {"all100": (samples, []), "n40": (cases + sorted(shuf[:25]), []),
           "n24p": (cases + sorted(shuf[:9]), sorted(shuf[9:])), "n24": (cases + sorted(shuf[:9]), [])}
for name, (rep, panel) in designs.items():
    (out / f"{name}.reported.txt").write_text("\n".join(rep) + "\n")
    (out / f"{name}.panel.txt").write_text("\n".join(panel) + ("\n" if panel else ""))
    print(name, len(rep), len(panel))
