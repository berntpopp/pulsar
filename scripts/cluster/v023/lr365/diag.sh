#!/usr/bin/env bash
# #365 measure-first. sbatch diag.sh <plat> <cache_dir> <outdir>   (needs $W/bin/lr_seed_diag)
#SBATCH -J lr365diag -p short -c 16 --mem=64G -t 3:59:00 --exclude=hpc-cpu-43
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
plat=$1 cache=$2 out=$3; mkdir -p "$out"
source "$B/cohorts/$plat.env"
[[ -s $out/$plat.reads.tsv ]] || "$PY" -I "$W/missed.py" select "$plat" "$cache" "$out"
wc -l "$out/$plat.missed.tsv" "$out/$plat.reads.tsv"
RAYON_NUM_THREADS=16 "$W/bin/lr_seed_diag" "$REF" "$GTF" "$B/pulsar_idx/sr_v3_rel21.pidx" "$out/$plat.reads.tsv" > "$out/$plat.diag.tsv"
"$PY" -I "$W/missed.py" table "$plat" "$out" "$out/$plat.diag.tsv" | tee "$out/$plat.table.md"
