#!/usr/bin/env bash
# H13b hidden-junction test: align one simulator's 2M 2x75 pairs with PULSAR against the SQANTI-SIM reduced
# GTF + its index, then score primary alignments.
#   sbatch h13b_job.sh <pulsar|rsem|flux> <tag> <pulsar-binary> [extra pulsar align args]
#   -> $H/out/<tag>/<sim>/{pulsar.bam,score.json,align.time}; PIDX=<index> overrides the shared index
#      (rebuild with `sbatch setup.sh index <binary> <name>.pidx` if a binary cannot read it).
#SBATCH -p short -c 16 --mem=32G -t 2:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/h13b/logs/job_%x_%j.log
set -euo pipefail
H=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/h13b MF=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa
sim=$1 tag=$2 bin=$3; shift 3
N=$H/sim/$sim O=$H/out/$tag/$sim PIDX=${PIDX:-$H/pulsar_reduced.pidx}
mkdir -p "$O"
{ hostname; md5sum "$bin"; echo "args: $*"; echo "index: $PIDX"; } >"$O/align.time"
/usr/bin/time -v -a -o "$O/align.time" "$bin" align --preset sr --fasta "$FA" --gtf "$H/reduced.gtf" --index "$PIDX" \
  --fq1 "$N/R1.fq.gz" --fq2 "$N/R2.fq.gz" --threads "${SLURM_CPUS_PER_TASK:-16}" -o "$O/pulsar.bam" "$@"
$MF/envs/freebayes/bin/samtools view -F 0x904 "$O/pulsar.bam" \
  | $MF/envs/annotation/bin/python3 -I "$H/h13b_score.py" "$N/truth.tsv" "$H/reduced.gtf" >"$O/score.json"
