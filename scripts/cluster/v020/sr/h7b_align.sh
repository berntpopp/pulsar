#!/usr/bin/env bash
#SBATCH --job-name=sr_h7b
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%A_%a.log
# H7b (24 samples) as pulsar-sim h7_cohort_benchmark.sh runs PULSAR; BAM for CTRL_01 + CASE_01..04.
#   sbatch -a 0-23 h7b_align.sh <arm>   arm = <tag>[on]; binary $V/target-<tag>-plain; 'on' adds --learn-single-fragment
set -euo pipefail
V=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020; SIM=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7b/sim
ARM=${1:?arm}; B=${ARM%on}; extra=(); [[ $ARM == *on ]] && extra=(--learn-single-fragment)
PULSAR=$V/target-$B-plain/release/pulsar
PIDX=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7_cohort/grch38_gencode_v46.primary.lowmem.pidx
D=$HOME/work/PULSAR/data/raw/h9_large
s=$(tail -n +2 "$SIM/cohort/samples.tsv" | cut -f1 | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")
O=$V/sr/h7b/$ARM && mkdir -p "$O" && a=$O/$s
[[ -s $a.qc.json ]] && exit 0
bam=(); [[ $s == CTRL_01 || $s == CASE_* ]] && bam=(-o "$a.bam")
/usr/bin/time -v "$PULSAR" align --fasta "$D/GRCh38.fa" --gtf "$D/gencode.v46.gtf" --index "$PIDX" \
  --fq1 "$SIM/$s/R1.fq.gz" --fq2 "$SIM/$s/R2.fq.gz" --threads "${SLURM_CPUS_PER_TASK:-16}" --primary-only --low-mem \
  --out-fraser "$a.fraser.tsv" --out-bedgraph "$a.bedgraph" --out-exon-counts "$a.exons.tsv" \
  --out-counts "$a.genes.tsv" --out-qc "$a.qc.json" "${bam[@]}" "${extra[@]}" 2>"$a.time.log"
