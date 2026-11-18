#!/usr/bin/env bash
# CPU A/B on one exclusive node: main vs given binaries on one B7 LR sample (first 400k reads), interleaved x2.
#   sbatch cpu_ab.sh <cohort> <sample> <tag> [tag...]   (tags: $R/bin/pulsar-<tag>; v023final = main)
#SBATCH -J lr365cpu -p medium -c 16 --exclusive --mem=0 -t 6:00:00 --exclude=hpc-cpu-43 --constraint=broadwell
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress
s=$2; shift 2
o=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365/cpu/$COH.$s; mkdir -p "$o"; cd "$o"
hostname; grep -m1 "model name" /proc/cpuinfo
fq=$SIM/$s/R1.fq.gz; [[ -s $fq ]] || fq=$SIM/$s/R1.fq
[[ -s in.fq ]] || { zcat -f "$fq" || true; } | head -n 1600000 > in.fq
export PULSAR_JUNCTION_NEUTRAL_RANK=1
for rep in 1 2; do for t in v023final "$@"; do
  /usr/bin/time -v -o "$t.$rep.time" "$R/bin/pulsar-$t" align --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" \
    --index "$B/pulsar_idx/sr_v3_rel21.pidx" --threads 16 --long in.fq -o x.sam 2> /dev/null; rm -f x.sam*
done; done
grep -H -E "User time|Elapsed|Maximum res" *.time
