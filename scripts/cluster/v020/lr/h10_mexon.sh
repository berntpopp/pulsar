#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-node -c 4 --mem=16G -t 2:00:00
#SBATCH -o ${SCRATCH:-/tmp/pulsar-scratch}/v020/lr/logs/%x_%j.log
# h10_mexon.sh <tag>...: middle-exon recall of h10/<ds>/<tag>.bam (+ the H10 minimap2 BAM if present) per dataset
set -euo pipefail
SCR=${SCRATCH:-/tmp/pulsar-scratch}; L=$SCR/v020/lr; C=$SCR/competitor_bench
PY=${WORK_ROOT:-$HOME}/miniforge/envs/annotation/bin/python3
for ds in ont_drna ont_cdna hifi; do
  bams=(); for t in "$@"; do bams+=("$L/h10/$ds/$t.bam"); done
  "$PY" -I "$L/scripts/mexon.py" "$L/shim/bin/samtools" "$C/sim/$ds/truth.bam" "${bams[@]}" | tee "$L/h10/$ds/mexon_$(IFS=_; echo "$*").jsonl"
done
