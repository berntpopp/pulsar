#!/usr/bin/env bash
# H9A run (v0.19.1 protocol): one `smoke h9` on GIAB HG002 ONT dRNA 3 x 25k reads, 16 threads.
# The GM24385 file of that protocol holds HG004 reads (results/giab_ont_labels.md); kept to reproduce the old numbers.
# Usage: sbatch -J h9_<tag>_r<n> h9a.sh <tag> <rep>   (binary: $V/target-<tag>/release/pulsar; tag e.g. i020-v3)
# rc=1 from `smoke h9` is the H9A gate verdict (gate_passed=false), not a crash.
#SBATCH -p short -c 16 --mem=48G -t 1:00:00 --constraint=broadwell --exclude=hpc-node
#SBATCH -o ${SCRATCH:-/tmp/pulsar-scratch}/v020/perf/logs/%x_%j.log
set -uo pipefail
grep -q "E5-2667 v4" /proc/cpuinfo || { echo "not E5-2667 v4: $(hostname)"; exit 3; }
V=${SCRATCH:-/tmp/pulsar-scratch}/v020
W=${PULSAR_ROOT:-$PWD}/data/raw/h9_large   # read-only refs/truth
tag=$1; rep=$2
BIN=$V/target-$tag/release/pulsar
RUN=$V/perf/h9a/${tag}_r$rep
rm -rf "$RUN"; mkdir -p "$RUN/data/raw/h9_large" "$RUN/results/raw"
# only HG002 ONT dRNA + refs + truth (no SG-NEx / PE files, so H9B/H9C have nothing to run)
for f in GRCh38.fa GRCh38.fa.fai gencode.v46.gtf HG002_GRCh38_v4.2.1_highconf.bed \
         HG002_GRCh38_v4.2.1_phased.vcf.gz HG002_GRCh38_v4.2.1.vcf.gz; do
  ln -s "$W/$f" "$RUN/data/raw/h9_large/$f"
done
ln -s "$V"/perf/h9a/fastq/HG002_GM*_ONT_dRNA.fastq.gz "$RUN/data/raw/h9_large/"
export PATH=$HOME/work/pulsar_bin:$PATH   # hap.py (runs xcmp when vcfeval is requested), whatshap, bcftools
{ hostname; grep -m1 'model name' /proc/cpuinfo; md5sum "$BIN"; } > "$RUN/host"
cd "$RUN"
RAYON_NUM_THREADS=16 /usr/bin/time -v -o "$RUN/time" \
  "$BIN" smoke h9 --repo-root "$RUN" --threads 16 --output "$RUN/h9.json" > "$RUN/stdout" 2> "$RUN/stderr"
echo "rc=$?" >> "$RUN/host"
md5sum "$RUN"/results/raw/HG002_pulsar_phased.vcf "$RUN"/results/raw/HG002_pulsar_asj.tsv >> "$RUN/host"
