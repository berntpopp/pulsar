#!/usr/bin/env bash
# 16 vs 3 threads, VCF-free ASE arm (--ase-from-calls --ase-overlap all --out-counts), one sample: md5 of genes.tsv.
#   BIN=<tag> S=<sample> sbatch det370.sh
#SBATCH -J det370 -p short -c 16 --mem=96G -t 4:00:00 --exclude=hpc-node
#SBATCH -o $SCRATCH/ase370/det370_%j.log
set -euo pipefail
B=$SCRATCH/b7
source "$B/scripts/pulsar/common.sh" sr
P=$SCRATCH/regress/bin/pulsar-${BIN:?}
IDX=$B/pulsar_idx/sr_v3_rel21.pidx
D=$SCRATCH/ase370/det_$BIN/${S:?}
for t in 16 3; do
  mkdir -p "$D/t$t" && cd "$D/t$t"
  "$P" align --preset sr --fasta "$REF" --gtf "$GTF" --index "$IDX" --threads "$t" \
    --pair "$SIM/$S/R1.fq.gz" "$SIM/$S/R2.fq.gz" --ase-from-calls --ase-overlap all --out-counts "$S.genes.tsv"
done
md5sum "$D"/t*/"$S.genes.tsv"
