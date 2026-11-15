#!/usr/bin/env bash
# First 10M pairs of B7 SR CTRL_02. Usage: sbatch sub.sh
#SBATCH -p short -c 4 --mem=4G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/sub_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
S=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/sim/sr/sim/CTRL_02
mkdir -p "$M/sub"
for r in R1 R2; do (zcat "$S/$r.fq.gz" | head -n 40000000 | gzip -1 >"$M/sub/$r.fq.gz") & done
wait
