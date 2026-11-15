#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 4 --mem=24G -t 1:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# bis_check.sh <setup> <sample> <bisect tag>: bisect build vs base and i020 (BAM records; fraser with zero-split rows dropped)
set -euo pipefail
L=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr; S=$L/h7c/$1; x=$2; b=$3
nz() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="n_split") c=i; print; next} $c+0>0' "$1"; }
for t in base i020; do
  bash "$L/scripts/bodycmp.sh" "$S/align_$b/$x.bam" "$S/align_$t/$x.bam"
  echo "fraser($b) vs fraser($t): raw diff lines $(diff "$S/align_$b/$x.fraser.tsv" "$S/align_$t/$x.fraser.tsv" | grep -c '^[<>]' || true)," \
    "n_split>0 diff lines $(diff <(nz "$S/align_$b/$x.fraser.tsv") <(nz "$S/align_$t/$x.fraser.tsv") | grep -c '^[<>]' || true)"
done
for t in base i020; do cmp -s "$S/align_$b/$x.genes.tsv" "$S/align_$t/$x.genes.tsv" && echo "genes.tsv == $t" || echo "genes.tsv != $t"; done
