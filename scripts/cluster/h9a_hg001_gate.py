"""Release gate for ONT direct RNA SNVs on HG001 (150,000 reads, not used for tuning), see results/H9A_dRNA_preset.md.
At DP >= 4 and DP >= 15: F1 at most 0.01 below the last release, and precision above minimap2 + bcftools.
Usage: h9a_hg001_gate.py <old.dp4> <old.dp15> <new.dp4> <new.dp15>   (hap.py *.summary.csv, same regions for both)"""
import csv
import sys

BCFTOOLS_PRECISION = {4: 0.262, 15: 0.197}
MAX_F1_LOSS = 0.01


def snp(path):
    with open(path, newline="") as f:
        row = next(r for r in csv.DictReader(f) if r["Type"] == "SNP" and r["Filter"] == "PASS")
    return float(row["METRIC.F1_Score"]), float(row["METRIC.Precision"])


def passes(depth, old_f1, new_f1, precision):
    return new_f1 >= old_f1 - MAX_F1_LOSS and precision > BCFTOOLS_PRECISION[depth]


assert passes(4, 0.286, 0.277, 0.53) and not passes(4, 0.286, 0.275, 0.53) and not passes(15, 0.4, 0.5, 0.19)
if len(sys.argv) != 5:
    sys.exit(__doc__)
old4, old15, new4, new15 = map(snp, sys.argv[1:])
ok = True
for depth, old, new in ((4, old4, new4), (15, old15, new15)):
    good = passes(depth, old[0], *new)
    ok &= good
    print(f"DP >= {depth}: F1 {old[0]:.3f} -> {new[0]:.3f}, precision {new[1]:.3f} "
          f"(bcftools {BCFTOOLS_PRECISION[depth]}): {'PASS' if good else 'FAIL'}")
sys.exit(not ok)
