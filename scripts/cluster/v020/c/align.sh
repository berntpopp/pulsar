#!/usr/bin/env bash
#SBATCH --job-name=c_align
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/logs/%x.%j.log
# Full-sample short-read PE alignment as h7c_align.sh (sr-pe, H7C_ASE=0) runs it, BAM always written.
#   sbatch align.sh <tag> <sim_dir> <sample> [extra pulsar args, e.g. --learn-single-fragment]
#   binary: $C/target-<tag>/release/pulsar (tag 'Xon' = binary X + --learn-single-fragment)
#   out:    $C/aln/<basename sim parent>_<tag>/<sample>.*
set -euo pipefail
C=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C
TAG=${1:?tag} SIM=${2:?sim dir} s=${3:?sample}; shift 3
B=${TAG%on}; extra=("$@"); [[ $TAG == *on ]] && extra+=(--learn-single-fragment)
PULSAR=$C/target-$B/release/pulsar
PIDX=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
O=$C/aln/$(basename "$(dirname "$SIM")")_$TAG && mkdir -p "$O" && a=$O/$s
[[ -s $a.genes.tsv ]] && exit 0
/usr/bin/time -v "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" \
  --threads "${SLURM_CPUS_PER_TASK:-16}" --primary-only --low-mem --pair "$SIM/$s/R1.fq.gz" "$SIM/$s/R2.fq.gz" \
  --out-fraser "$a.fraser.tsv" --out-bedgraph "$a.bedgraph" --out-exon-counts "$a.exons.tsv" --out-counts "$a.genes.tsv" \
  --out-ir "$a.ir.tsv" --out-dog "$a.dog.tsv" --out-qc "$a.qc.json" -o "$a.bam" "${extra[@]}" 2>"$a.time.log"
