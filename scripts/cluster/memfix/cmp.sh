#!/usr/bin/env bash
# Compare the outputs of two measure.sh labels (e.g. base = v0.20.0 vs a fix). Usage: sbatch cmp.sh <a> <b>
#SBATCH -p short -c 8 --mem=24G -t 2:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/cmp_%j.log
set -uo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix A=$1 B=$2
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH
for d in 10M full; do
  a=$M/out/$A-$d b=$M/out/$B-$d
  echo "== $d"
  for f in f.tsv c.tsv ir.tsv dog.tsv v.vcf qc.json; do
    if cmp -s "$a/$f" "$b/$f"; then echo "same $f"; else echo "DIFF $f"; fi
  done
  if cmp -s "$a/x.bam" "$b/x.bam"; then echo "same x.bam (bytes)"; else echo "x.bam bytes differ"; fi
  samtools view -H "$a/x.bam" | grep '^@HD'
  samtools view -H "$b/x.bam" | grep '^@HD'
  samtools index -@ 8 "$b/x.bam" "$M/out/$B-$d.bai" && echo "$B BAM indexes (coordinate-sorted)"
  # same records, ignoring order
  for x in "$a" "$b"; do samtools view -@ 4 "$x/x.bam" | LC_ALL=C sort -S 8G --parallel=8 | sha256sum | cut -c1-16; done
done
