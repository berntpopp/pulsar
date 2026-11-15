#!/usr/bin/env bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 16 --mem=64G -t 6:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# h10_pair.sh <ds> <suffix>: base then i020 on the same node (CPU-h comparable), tags base_<suffix>/i020_<suffix>
set -euo pipefail
L=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr
for t in base i020; do bash "$L/scripts/h10_long.sh" "${t}_$2" "$L/bin/pulsar_$t" "$1"; done
