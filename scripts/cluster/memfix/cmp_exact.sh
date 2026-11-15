#!/usr/bin/env bash
# Exact output comparison of two prof.sh/measure.sh labels at one depth: every TSV/VCF/JSON
# byte-for-byte; the BAM's header (minus the @PG CL:, which names the binary and output paths)
# and its records in file order. Usage: sbatch cmp_exact.sh <label a> <label b> <10M|full>
#SBATCH -p short -c 4 --mem=8G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/cmpx_%j.log
set -uo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH
a=$M/out/$1-$3 b=$M/out/$2-$3
echo "== $1 vs $2 at $3"
for f in f.tsv c.tsv ir.tsv dog.tsv v.vcf qc.json; do
  if cmp -s "$a/$f" "$b/$f"; then echo "same $f"; else echo "DIFF $f"; fi
done
hdr() { samtools view --no-PG -H "$1" | sed 's/\tCL:.*//' | sha256sum | cut -c1-16; }
recs() { samtools view -@ 2 "$1" | sha256sum | cut -c1-16; }
[[ $(hdr "$a/x.bam") == $(hdr "$b/x.bam") ]] && echo "same x.bam header (bar @PG CL)" || echo "DIFF x.bam header"
ra=$(recs "$a/x.bam") rb=$(recs "$b/x.bam")
[[ $ra == "$rb" ]] && echo "same x.bam records in order ($ra)" || echo "DIFF x.bam records ($ra vs $rb)"
