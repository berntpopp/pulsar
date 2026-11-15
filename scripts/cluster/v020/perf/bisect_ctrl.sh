#!/usr/bin/env bash
# Output attribution: align H7 CTRL_01 (10M PE 2x150) once with $V/target-<tag>-plain and hash the outputs.
# Usage: sbatch -J bis_<tag> bisect_ctrl.sh <tag>   -> $V/perf/bisect/<tag>.{bam,genes.tsv,fraser.tsv,qc.json,hash}
#SBATCH -p short -c 16 --mem=48G -t 1:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/perf/logs/%x_%j.log
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; V=$SCR/v020; P=$V/perf
W=/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
D=$SCR/h7_cohort/sim/CTRL_01; tag=$1; o=$P/bisect/$tag; mkdir -p "$P/bisect"
"$V/target-$tag-plain/release/pulsar" align --threads 16 --index "$SCR/competitor_bench/index/pulsar_main.pidx" \
  --fasta "$W/GRCh38.fa" --gtf "$W/gencode.v46.gtf" --pair "$D/R1.fq.gz" "$D/R2.fq.gz" \
  -o "$o.bam" --out-counts "$o.genes.tsv" --out-fraser "$o.fraser.tsv" --out-qc "$o.qc.json"
{ "$PY" -I "$P/bamhash.py" "$o.bam"; md5sum "$o.genes.tsv" "$o.fraser.tsv" "$o.qc.json"; } > "$o.hash"
