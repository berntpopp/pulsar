#!/usr/bin/env bash
# Exact output comparison of two prof.sh/measure.sh labels at one depth: every TSV/VCF/JSON
# byte-for-byte; the BAM's header (minus the @PG DS:config_sha256 and CL:, which name the config,
# binary and output paths) and its records in file order. Exits 1 on any difference or missing BAM.
# Long-read labels (prof.sh ont_cdna|hifi): p.vcf, asj.tsv, the SAM bar @PG and b's SAM sidecar digest.
# Usage: sbatch cmp_exact.sh <label a> <label b> <10M|full|1M|deep|ont_cdna|hifi>
#SBATCH -p short -c 4 --mem=8G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/cmpx_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH
a=$M/out/$1-$3 b=$M/out/$2-$3 rc=0
echo "== $1 vs $2 at $3"
for f in f.tsv c.tsv ir.tsv dog.tsv v.vcf qc.json p.vcf asj.tsv; do
  [[ -e $a/$f || -e $b/$f ]] || continue # long-read labels have p.vcf/asj.tsv, short-read the rest
  if cmp -s "$a/$f" "$b/$f"; then echo "same $f"; else echo "DIFF $f"; rc=1; fi
done
if [[ -s $a/x.sam ]]; then # long reads: SAM minus @PG (paths), and its sidecar digest vs the file
  sam() { grep -v '^@PG' "$1" | sha256sum | cut -c1-16; }
  sa=$(sam "$a/x.sam") sb=$(sam "$b/x.sam")
  if [[ $sa == "$sb" ]]; then echo "same x.sam bar @PG ($sa)"; else echo "DIFF x.sam ($sa vs $sb)"; rc=1; fi
  d=$(sha256sum <"$b/x.sam" | cut -c1-64)
  if grep -q "$d" "$b/x.sam.prov.json"; then echo "b x.sam.prov.json digest ok"; else echo "DIFF b sidecar digest"; rc=1; fi
  exit $rc
fi
[[ -s $a/x.bam && -s $b/x.bam ]] || { echo "missing x.bam"; exit 1; }
hdr() { samtools view --no-PG -H "$1" | sed 's/\tDS:config_sha256=[0-9a-f]*//; s/\tCL:.*//' | sha256sum | cut -c1-16; }
recs() { samtools view -@ 2 "$1" | sha256sum | cut -c1-16; }
ha=$(hdr "$a/x.bam")
hb=$(hdr "$b/x.bam")
if [[ $ha == "$hb" ]]; then echo "same x.bam header (bar @PG DS/CL)"; else echo "DIFF x.bam header"; rc=1; fi
ra=$(recs "$a/x.bam")
rb=$(recs "$b/x.bam")
if [[ $ra == "$rb" ]]; then echo "same x.bam records in order ($ra)"; else echo "DIFF x.bam records ($ra vs $rb)"; rc=1; fi
exit $rc
