#!/usr/bin/env bash
# B7 LR arm with a given binary (copy of v022/b7_rc2/align.sh, LR branch only):
#   TOOL=<arm> PBIN=<pulsar binary> [NR=0|1] sbatch -a 0-23%8 align_lr.sh <cohort> [outroot] [tag=align]
# B7 LR flags + --out-fusions, env PULSAR_JUNCTION_NEUTRAL_RANK=$NR (default 1, as rc2). SAM -> sha256 -> BAM.
# Determinism reruns (tag != align) keep only the SAM sha256.
#SBATCH -J lr365arm -p short -c 16 --mem=80G -t 4:00:00 --exclude=hpc-cpu-43
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
IDX=$B/pulsar_idx/sr_v3_rel21.pidx
OUT=${2:-$R} TAG=${3:-align}
s=$(nth_sample "${SLURM_ARRAY_TASK_ID:?}")
[[ -n $s ]] || { echo "no sample $SLURM_ARRAY_TASK_ID"; exit 1; }
mkdir -p "$OUT/$s" && cd "$OUT/$s"
tlog=$TL/$TAG.$s.time
[[ $TAG != align ]] && tlog=$B/logs/time/${TOOL}_det/$COH/$TAG.$s.time && mkdir -p "$(dirname "$tlog")"
hostname; grep -m1 "model name" /proc/cpuinfo
[[ -s $s.sam.sha256 ]] && { echo "done $s"; exit 0; }
export PULSAR_JUNCTION_NEUTRAL_RANK=${NR:-1}
fq=$SIM/$s/R1.fq.gz; [[ -s $fq ]] || fq=$SIM/$s/R1.fq
timed "$tlog" "${PBIN:?}" align --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" --index "$IDX" --threads "$THREADS" \
  --long "$fq" -o "$s.sam" --out-phased-vcf "$s.phased.vcf" --out-asj "$s.asj.tsv" --out-fusions "$s.fusions.tsv"
[[ $TAG == align ]] && "$SAMTOOLS" view -@ 4 -b -o "$s.bam.tmp" "$s.sam" && mv "$s.bam.tmp" "$s.bam"
sha256sum "$s.sam" > "$s.sam.sha256" && rm "$s.sam"
ls -l
