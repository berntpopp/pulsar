#!/usr/bin/env bash
# #370: real-data cost of the editing-pattern rules. HG002 GM24385 Illumina PE RNA-seq (LCL, first 200k pairs,
# data_manifest hg002_gm24385_illumina_pe_r1/r2) VCF-free through pulsar-<BIN> (GRCh38 = the B7 index/GTF),
# then hg002_wca.py classifies the genotyper's 0/1 SNVs by rule (ADAR / APOBEC1-WCA / other) vs GIAB v4.2.1.
#   BIN=<tag> sbatch hg002.sh
#SBATCH -J hg002 -p short -c 16 --mem=96G -t 4:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/ase370/hg002_%j.log
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
H=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/pulsar_h9/data/raw/h9_large
D=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/ase370/hg002_${BIN:?}
mkdir -p "$D" && cd "$D"
/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress/bin/pulsar-$BIN align --preset sr \
  --fasta "$B/sim/sr/sim/cohort/reference.fa" --gtf "$B/sim/sr/sim/cohort/aligner.gtf" --index "$B/pulsar_idx/sr_v3_rel21.pidx" \
  --threads 16 --pair "$H/HG002_GM24385_Illumina_PE_1.fastq.gz" "$H/HG002_GM24385_Illumina_PE_2.fastq.gz" \
  --ase-from-calls --ase-overlap all --out-counts hg002.genes.tsv --out-vcf hg002.vcf
/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3 -I \
  /data/cephfs-1/scratch/groups/scholl/users/poppb_c/ase370/hg002_wca.py hg002.vcf > wca.txt
cat wca.txt
