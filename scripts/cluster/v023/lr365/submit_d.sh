#!/usr/bin/env bash
# Submit everything for tag $1 (login node): build, subsets, LR gate arm + scoring, 16v3 det, CPU A/B. Prints job ids.
set -euo pipefail
t=${1:?tag}
R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
cd "$R/scripts_v022/regress"
b=$(sbatch --parsable build.sh "$t")
ln -sf "$R/bin/pulsar-$t" "$W/bin/pulsar-$t"
mkdir -p "$W/abl/$t" "$B/logs/lr365"
ids=$b
for p in hifi ont_drna ont_cdna; do
  for f in $p.truth.fq $p.truth.tsv $p.ctrl.fq $p.ctrl.tsv; do ln -sf "$W/abl/abl1/$f" "$W/abl/$t/"; done
  ids+=,$(sbatch --parsable -p short -t 3:59:00 -d afterok:$b -o "$W/logs/%x_%j.log" "$W/ablate.sh" $p "$t" base)
  mem=64G; [[ $p == ont_cdna ]] && mem=48G
  a=$(TOOL=$t PBIN=$R/bin/pulsar-$t NR=1 sbatch --parsable --mem=$mem -d afterok:$b -o "$B/logs/lr365/%x_%A_%a.log" -a 0-23%8 "$W/align_lr.sh" $p)
  s=$(sbatch --parsable -d afterany:$a "$M/scripts/v022/b7_rc2/score.sh" $p ${t}_$p --pulsar-dir "$t" \
    --shared-cache "$B/scores/b7/cache_$p" --sections junctions,fusion --pulsar-fusion-min-reads 2)
  ids+=,$a,$s
  for smp in CTRL_01 CASE_01; do
    ids+=,$(PBIN=$R/bin/pulsar-$t sbatch --parsable --mem=$mem -d afterok:$b -o "$W/logs/%x_%j.log" "$W/det.sh" $p $smp "$W/det_$t")
  done
done
for c in ont_cdna hifi; do ids+=,$(sbatch --parsable -d afterok:$b -o "$W/logs/%x_%j.log" "$W/cpu_ab.sh" $c CTRL_01 "$t"); done
echo "$ids" > "$W/ids_$t.txt"; echo "$ids"
