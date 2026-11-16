#!/usr/bin/env bash
# B7 SR cohort arm with another PULSAR binary, run exactly like the primary (VCF-free) arm
# $B/runs/pulsar_novcf/sr: the B7 align.sh / cohort.sh with PULSAR swapped for <bin>, outputs in
# $B/runs/<arm>/sr, time logs in $B/logs/time/<arm>/sr. Then the B7 scorer on that arm.
# Usage (login node): bash b7_arm.sh <arm> <pulsar bin> [index (default: the cohort's sr.pidx)]
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7 P=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar
arm=$1 bin=$2 idx=${3:-} W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/scripts/v021/b7_$1
mkdir -p "$W" "$B/logs/pulsar/sr_$arm"
for f in align.sh cohort.sh; do # same job, binary swapped right after common.sh
  sed "s#^source .*/common.sh \"\$1\"\$#&\nPULSAR=$bin${idx:+\nIDX=$idx}#" "$P/$f" >"$W/$f"
  grep -q "^PULSAR=$bin" "$W/$f" || { echo "could not patch $f"; exit 1; }
done
n=$(($(wc -l <"$B/sim/sr/sim/cohort/samples.tsv") - 1))
sb() { TOOL=$arm sbatch --parsable -o "$B/logs/pulsar/sr_$arm/%x_%A_%a.log" "$@"; }
a=$(sb ${DEP:+-d "$DEP"} -a "0-$((n - 1))%100" "$W/align.sh" sr) # DEP=afterok:<index job>
c=$(sb -d "afterok:$a" "$W/cohort.sh" sr)
s=$(OUT=$B/scores/sr_$arm sb -d "afterok:$c" "$B/scripts/score/score.sh" sr --pulsar-dir "$arm")
echo "arm $arm ($n samples): align $a cohort $c score $s"
