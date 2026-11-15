#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 4 --mem=16G -t 2:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# h10_mexon.sh <tag>...: middle-exon recall of h10/<ds>/<tag>.bam (+ the H10 minimap2 BAM if present) per dataset
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; L=$SCR/v020/lr; C=$SCR/competitor_bench
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
for ds in ont_drna ont_cdna hifi; do
  bams=(); for t in "$@"; do bams+=("$L/h10/$ds/$t.bam"); done
  "$PY" -I "$L/scripts/mexon.py" "$L/shim/bin/samtools" "$C/sim/$ds/truth.bam" "${bams[@]}" | tee "$L/h10/$ds/mexon_$(IFS=_; echo "$*").jsonl"
done
