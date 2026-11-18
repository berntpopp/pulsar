#!/usr/bin/env bash
# #370 follow-up: b7/analysis/ase/arm370.sh with the binary as a parameter (runs/<TOOL>/sr/<s>/<s>.genes.tsv).
#   ARM=calls|panel BIN=<tag> sbatch -a 0-99%25 arm370f.sh   (binary $REG/bin/pulsar-<tag>, TOOL=ase370f_<tag>_<ARM>)
#SBATCH -J ase370f -p short -c 16 --mem=96G -t 4:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/logs/ase370f_%A_%a.log
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
TOOL=ase370f_${BIN:?}_${ARM:?}
source "$B/scripts/pulsar/common.sh" sr
PULSAR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress/bin/pulsar-$BIN
IDX=$B/pulsar_idx/sr_v3_rel21.pidx
s=$(nth_sample "${SLURM_ARRAY_TASK_ID:?}")
[[ -n $s ]] || { echo "no sample $SLURM_ARRAY_TASK_ID"; exit 1; }
mkdir -p "$R/$s" && cd "$R/$s"
[[ -s $s.genes.tsv ]] && { echo "done $s"; exit 0; }
case $ARM in
  panel) extra=(--vcf "$B/runs/pulsar_panelvcf/sr/$s/$s.panel.vcf" --ase-overlap all) ;;
  calls) extra=(--ase-from-calls --ase-overlap all) ;;
  *) echo "bad ARM $ARM"; exit 2 ;;
esac
timed "$TL/align.$s.time" "$PULSAR" align --preset sr --fasta "$REF" --gtf "$GTF" --index "$IDX" --threads "${THREADS_OVERRIDE:-$THREADS}" \
  --pair "$SIM/$s/R1.fq.gz" "$SIM/$s/R2.fq.gz" "${extra[@]}" --out-counts "$s.genes.tsv.tmp"
mv "$s.genes.tsv.tmp" "$s.genes.tsv"
ls -l
