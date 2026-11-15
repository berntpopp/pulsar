#!/usr/bin/env bash
#SBATCH --job-name=sr_ase
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%A_%a.log
# The ASE (--vcf) run of h7c_align.sh alone, for an align dir whose main run was made with H7C_ASE=0.
#   sbatch -a 1-15 h7c_ase.sh <pulsar> <align_dir>     (array index = CASE_<NN>)
set -euo pipefail
PULSAR=${1:?pulsar} A=${2:?align dir}
s=$(printf "CASE_%02d" "$SLURM_ARRAY_TASK_ID") a=$A/$s
SIM=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7c/h7c/sim
PIDX=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
[[ -s $a.vcf.genes.tsv ]] && exit 0
/usr/bin/time -v "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" --threads "${SLURM_CPUS_PER_TASK:-16}" \
  --primary-only --low-mem --pair "$SIM/$s/R1.fq.gz" "$SIM/$s/R2.fq.gz" \
  --vcf "$D/HG002_GRCh38_v4.2.1_phased.vcf.gz" --out-counts "$a.vcf.genes.tsv" 2>"$a.vcf.log"
