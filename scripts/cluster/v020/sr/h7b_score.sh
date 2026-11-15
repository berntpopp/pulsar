#!/usr/bin/env bash
#SBATCH --job-name=sr_h7b_score
#SBATCH --partition=medium
#SBATCH --cpus-per-task=8
#SBATCH --mem=160G
#SBATCH --time=8:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%j.log
# Score one H7b arm (sbatch h7b_score.sh <arm>) -> $V/sr/h7b/scores_<arm>/
# Scorers as in v0.19/v0.19.1: pulsar-sim v0.2-maturity (score-junction-counts / score-counts / score),
# competitor_bench h10_tools.py junction counter for BAM rows, pulsar-analyses deep-intronic screen +
# score_deep_intronic.py, $V/C/fj.py (BAM false jx + pseudoexon fragments), nfj.py (native false jx).
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; V=$SCR/v020; H=$SCR/h7b; SIMD=$H/sim
ARM=${1:?arm}; A=$V/sr/h7b/$ARM S=$V/sr/h7b/scores_$ARM; mkdir -p "$S"
MAT=$HOME/work/pulsar-sim-v0.2-maturity; PSIM=$MAT/target/release/pulsar-sim
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
export PATH=$V/sr/shim/bin:$PATH   # samtools 1.21 (freebayes env); old envs lost libdeflate
D=$HOME/work/PULSAR/data/raw/h9_large
md5sum "$PSIM" > "$S/scorer.md5"
one() {
  local s=$1
  [[ -s $S/$s.junctions.json ]] || "$PSIM" score-junction-counts --truth-dir "$SIMD/$s" --calls "$A/$s.fraser.tsv" \
    --outliers "$SIMD/cohort/truth_splicing_outliers.tsv" --out "$S/$s.junctions.json" >/dev/null || echo "jx fail $s"
  [[ -s $S/$s.counts.json ]] || "$PSIM" score-counts --truth "$SIMD/cohort/truth_counts.tsv" --counts "$A/$s.genes.tsv" \
    --sample "$s" --out "$S/$s.counts.json" >/dev/null || echo "count fail $s"
  [[ -s $A/$s.bam ]] || return 0
  [[ -s $S/$s.bamjx.tsv ]] || samtools view -F 0x904 "$A/$s.bam" | "$PY" -I "$SCR/competitor_bench/scripts/h10_tools.py" junctions "$s" > "$S/$s.bamjx.tsv"
  [[ -s $S/$s.bam.junctions.json ]] || "$PSIM" score-junction-counts --truth-dir "$SIMD/$s" --calls "$S/$s.bamjx.tsv" \
    --outliers "$SIMD/cohort/truth_splicing_outliers.tsv" --out "$S/$s.bam.junctions.json" >/dev/null || echo "bamjx fail $s"
  if [[ $s == CTRL_01 || $s == CASE_01 ]]; then
    [[ -s $S/$s.alignment.json ]] || "$PSIM" score --truth-dir "$SIMD/$s" --sam "$A/$s.bam" --out "$S/$s.alignment.json" >/dev/null || echo "aln fail $s"
  fi
}
export -f one; export A S SIMD PSIM SCR PY
tail -n +2 "$SIMD/cohort/samples.tsv" | cut -f1 | xargs -P 6 -I{} bash -c 'one {}'
# deep-intronic screen (config as h7_cohort_benchmark.sh)
# pulsar-analyses master ca92ce6 (as h7c_score.sh): ~/work/pulsar-analyses classifies the 4 H7b pseudoexons one-sided (0/4)
ANALYSES=$SCR/h7c/src/pulsar-analyses
O=$V/sr/h7b/analyses_$ARM && mkdir -p "$O"
cat >"$O/config.yaml" <<EOC
fasta: "$D/GRCh38.fa"
gtf: "$D/gencode.v46.gtf"
nygc_1kg_base_url: ""
clinvar_vcf: ""
hgmd_vcf: ""
spidex_vcf: ""
dbscsnv_vcf: ""
primary_only: true
low_mem: true
min_intronic_dist_bp: 50
min_split_reads: 3
min_pseudoexon_len_bp: 30
max_pseudoexon_len_bp: 350
max_rare_carriers: 6
cis_window_bp: 200
max_intronic_af: 0.02
EOC
[[ -s $O/outliers.tsv ]] || (cd "$ANALYSES" && "$PY" workflow/scripts/discover_deep_intronic.py --config "$O/config.yaml" \
  --align-dir "$A" --out-qc "$O/qc.tsv" --out-outliers "$O/outliers.tsv" --out-variants "$O/variants.tsv" \
  --out-report "$O/REPORT.md") >"$O/run.log" 2>&1 || echo "deep-intronic failed"
"$PY" -I "$MAT/scripts/cluster/score_deep_intronic.py" "$SIMD/cohort/truth_sample_events.tsv" "$O/outliers.tsv" > "$S/deep_intronic.json"
"$PY" -I "$V/C/fj.py" "$A" "$SIMD" > "$S/fj.tsv"
"$PY" -I "$V/sr/scripts/nfj.py" "$A" "$SIMD" > "$S/nfj.tsv"
echo "done $S"
