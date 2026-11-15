#!/usr/bin/env bash
#SBATCH --job-name=c_seqs
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=0:30:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/logs/%x.%j.log
# truth records (SEQ, NM) of the lost reads + reference windows of their overhangs
SAM=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools
S=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; C=$S/v020/C
for s in CASE_01 CASE_03 CASE_04; do
  cut -f2 $C/lost/h7b_$s.tsv | grep CASE_ > $C/lost/$s.names
  $SAM view -@3 $S/h7b/sim/$s/truth.bam | grep -F -w -f $C/lost/$s.names > $C/lost/h7b_$s.truth.sam &
done
cut -f2 $C/lost/h7c_CASE_07.tsv | grep CASE_ > $C/lost/CASE_07.names
$SAM view -@3 $S/h7c/h7c/sim/CASE_07/truth.bam | grep -F -w -f $C/lost/CASE_07.names > $C/lost/h7c_CASE_07.truth.sam
wait
