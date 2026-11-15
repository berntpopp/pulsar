#!/usr/bin/env bash
# Peak-RSS measurement of `pulsar align` (B7 VCF-free SR flags) on B7 CTRL_02 at 10M and 30M pairs.
# Run on the bih-hpc login node; it only submits jobs:
#   scripts/cluster/memfix/measure.sh <pulsar binary> <label>
#   -> $M/out/<label>-10M/ and <label>-full/ with time.log (time -v), rss.txt (t, VmRSS kB, spill bytes / 2 s)
#   -> $M/logs/summary_<label>_<job>.log (peak RSS, wall, CPU, spill peak, RSS every ~5 min)
# Compare two labels' outputs with: sbatch cmp.sh <label a> <label b>
set -euo pipefail
bin=${1:?pulsar binary} label=${2:?label}
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$M/logs" "$M/out"
dep=()
if [[ ! -s $M/sub/R2.fq.gz ]]; then
  dep=(--dependency=afterok:"$(sbatch --parsable "$here/sub.sh")")
fi
r10=$(sbatch --parsable "${dep[@]}" "$here/run.sh" "$bin" "$label" 10M)
rfull=$(sbatch --parsable "$here/run.sh" "$bin" "$label" full)
s=$(sbatch --parsable --dependency=afterany:"$r10:$rfull" -p short -c 1 --mem=1G -t 0:10:00 \
  -o "$M/logs/summary_${label}_%j.log" --wrap "bash $here/summary.sh $label")
echo "label=$label 10M=$r10 full=$rfull summary=$s"
