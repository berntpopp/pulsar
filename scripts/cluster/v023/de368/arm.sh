#!/usr/bin/env bash
# #368 block-ambiguity arm: counts-only SR run (gate 5 reads only genes.tsv -> DESeq2).
#   BIN=<pulsar> FLAGS="<count flags>" TOOL=<arm> [THR=<threads>] [OUTSUB=<subdir>] sbatch -a <ids> arm.sh sr
#SBATCH -J de368 -p short -c 16 --mem=64G -t 4:00:00 --exclude=hpc-cpu-43 --nice=500
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/de368/logs/%x_%A_%a.log
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
IDX=$B/pulsar_idx/sr_v3_rel21.pidx
s=$(nth_sample "${SLURM_ARRAY_TASK_ID:?}")
[[ -n $s ]] || { echo "no sample $SLURM_ARRAY_TASK_ID"; exit 1; }
thr=${THR:-$THREADS} out=$R/${OUTSUB:+$OUTSUB/}$s
mkdir -p "$out" && cd "$out"
[[ -s $s.genes.tsv ]] && { echo "done $s"; exit 0; }
read -ra fl <<<"${FLAGS:-}"
hostname; grep -m1 "model name" /proc/cpuinfo; md5sum "$BIN"
export PULSAR_JUNCTION_EXACT_ANNOT=1
timed "$TL/align${OUTSUB:+_$OUTSUB}.$s.time" "$BIN" align --preset sr --fasta "$REF" --gtf "$GTF" --index "$IDX" \
  --threads "$thr" --pair "$SIM/$s/R1.fq.gz" "$SIM/$s/R2.fq.gz" "${fl[@]}" --out-counts "$s.genes.tsv.tmp"
mv "$s.genes.tsv.tmp" "$s.genes.tsv"
