#!/usr/bin/env bash
# Build the B7 SR index (cohort reference + aligner.gtf) with /usr/bin/time -v, then report its
# load (PULSAR_MEM_REPORT=1 `align` on 2 read pairs). Usage: sbatch --exclusive --constraint=cascadelake index.sh <pulsar bin> <out.pidx>
#SBATCH -p short -c 16 --mem=96G -t 2:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/index_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
C=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/sim/sr/sim/cohort
bin=$1 out=$2
{ hostname; lscpu | grep 'Model name'; }
/usr/bin/time -v "$bin" index --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --threads 16 -o "$out" 2>&1 |
  grep -E 'Elapsed \(wall|Maximum resident|User time|System time|Exit status'
ls -l "$out"
mkdir -p "$M/tiny"
[[ -s $M/tiny/R2.fq.gz ]] || for r in 1 2; do (set +o pipefail; zcat "$M/sub1/R$r.fq.gz" | head -n 8 | gzip >"$M/tiny/R$r.fq.gz"); done
PULSAR_MEM_REPORT=1 /usr/bin/time -v "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" \
  --index "$out" --threads 16 --pair "$M/tiny/R1.fq.gz" "$M/tiny/R2.fq.gz" -o "$M/tiny/x-$SLURM_JOB_ID.bam" 2>&1 |
  grep -E 'mem|hash|index|Elapsed \(wall|Maximum resident|Exit status' | head -40
