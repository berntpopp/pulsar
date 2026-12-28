#!/usr/bin/env bash
# One regression-matrix cell: run <pulsar bin> on cell <name> into <side dir>/<name>/ (outputs only;
# log -> <side dir>/<name>.log, exit code -> <side dir>/<name>.rc). Submitted by run.sh.
# Usage: sbatch cell.sh <pulsar bin> <side dir> <cell>   (inputs under $PULSAR_GATE, see stage.sh)
#SBATCH -p short -c 16 --mem=64G -t 4:00:00 --exclude=hpc-cpu-43,hpc-cpu-3
set -uo pipefail
G=${PULSAR_GATE:-/data/cephfs-2/unmirrored/groups/scholl/users/poppb_c/pulsar-gate} # inputs (stage.sh), unpurged
B=$G/b7 I=${PULSAR_GATE_IDX:-$G/b7/pulsar_idx} H=$G/v020/h13b
REPO_ROOT=${PULSAR_REPO_ROOT:-$HOME/work/PULSAR}
P=$B/pilot/sr/sim C=$B/pilot/sr/sim/cohort
bin=$1 side=$2 cell=$3 o=$2/$3
rm -rf "$o" "$o.rc"; mkdir -p "$o" # no stale .rc if this job dies before writing one
t=16; [[ $cell == *_t3 ]] && t=3
sr=(align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --index "$I/pilot_sr.pidx" --threads "$t")
all=(--out-fraser "$o/f.tsv" --out-counts "$o/c.tsv" --out-bedgraph "$o/cov.bedgraph" --out-exon-counts "$o/e.tsv"
  --out-ir "$o/ir.tsv" --out-dog "$o/dog.tsv" --out-qc "$o/qc.json" --out-vcf "$o/v.vcf") # --out-vcf last: sr_pe250
pe() { echo --pair "$P/$1/R1.fq.gz" "$P/$1/R2.fq.gz"; }
lr() { # lr <mode>: pilot CTRL_01 long reads of one preset
  local m=$1 L=$B/pilot/$1/sim
  "$bin" align --preset "${m/_/-}" --fasta "$L/cohort/reference.fa" --gtf "$L/cohort/aligner.gtf" --index "$I/pilot_$m.pidx" \
    --threads "$t" --long "$L/CTRL_01/R1.fq.gz" -o "$o/x.sam" --out-phased-vcf "$o/p.vcf" --out-asj "$o/asj.tsv"
}
cohort() { # 32 pilot SR quarter-samples (prep.sh; splice-screen needs >= 25) -> fraser + counts, then both cohort commands
  local d s ss=() sc=()
  for d in "$G"/in/q/*_q?; do
    s=${d##*/}
    "$bin" "${sr[@]}" --pair "$d/R1.fq.gz" "$d/R2.fq.gz" --out-fraser "$o/$s.f.tsv" --out-counts "$o/$s.c.tsv" || return 1
    ss+=("$s=$o/$s.f.tsv") sc+=("$s=$o/$s.c.tsv")
  done
  "$bin" splice-screen -o "$o/screen.tsv" "${ss[@]}" && "$bin" outrider -o "$o/outrider.tsv" "${sc[@]}"
}
run() {
  case $cell in
    sr_pe | sr_pe_t3) "$bin" "${sr[@]}" $(pe CTRL_01) -o "$o/x.bam" "${all[@]}" ;;
    sr_vcf) "$bin" "${sr[@]}" $(pe CASE_01) --vcf "$P/CASE_01/truth_variants.vcf" -o "$o/x.bam" "${all[@]}" ;;
    sr_panel)
      local vs=()
      "$bin" --help 2>&1 | grep -q -- '--vcf-sample' && vs=(--vcf-sample HG02870)
      "$bin" "${sr[@]}" $(pe CTRL_02) --vcf "$B/geno/panel_pilot.vcf.gz" "${vs[@]}" -o "$o/x.bam" "${all[@]}" ;;
    sr_se) "$bin" "${sr[@]}" --single "$P/CTRL_01/R1.fq.gz" -o "$o/x.bam" "${all[@]}" ;;
    sr_pe250) # --out-vcf rejects > 192 bp reads (packed short-read limit), so all outputs bar that one
      "$bin" "${sr[@]}" --pair "$G/in/pe250/R1.fq.gz" "$G/in/pe250/R2.fq.gz" -o "$o/x.bam" "${all[@]:0:${#all[@]}-2}" ;;
    sr_2pass) "$bin" "${sr[@]}" $(pe CASE_03) --two-pass -o "$o/x.bam" "${all[@]}" ;;
    sr_cram) "$bin" "${sr[@]}" $(pe CTRL_01) -o "$o/x.cram" ;;
    sr_sam) "$bin" "${sr[@]}" $(pe CTRL_01) -o "$o/x.sam" ;;
    sr_full10m_vcf) # B7 full-genome CTRL_02, first 10M pairs (memfix/sub.sh), its truth VCF
      local S=$B/sim/sr/sim
      "$bin" align --preset sr --fasta "$S/cohort/reference.fa" --gtf "$S/cohort/aligner.gtf" --index "$I/sr.pidx" \
        --threads "$t" --pair "$G/memfix/sub/R1.fq.gz" "$G/memfix/sub/R2.fq.gz" \
        --vcf "$S/CTRL_02/truth_variants.vcf" -o "$o/x.bam" "${all[@]}" ;;
    h13b) # v0.20 H13b hidden-junction fixture: 2M 2x75 GRCh38 pairs, reduced GTF
      "$bin" align --preset sr --fasta "$G/ref/GRCh38.fa" --gtf "$H/reduced.gtf" \
        --index "$H/pulsar_reduced.pidx" --threads "$t" --fq1 "$H/sim/pulsar/R1.fq.gz" --fq2 "$H/sim/pulsar/R2.fq.gz" \
        -o "$o/x.bam" --out-fraser "$o/f.tsv" --out-counts "$o/c.tsv" --out-qc "$o/qc.json" ;;
    lr_drna) lr ont_drna ;;
    lr_cdna) lr ont_cdna ;;
    lr_hifi | lr_hifi_t3) lr hifi ;;
    lr_cdna_full) # B7 full-genome ont_cdna CTRL_01
      local S=$B/sim/ont_cdna/sim
      "$bin" align --preset ont-cdna --fasta "$S/cohort/reference.fa" --gtf "$S/cohort/aligner.gtf" \
        --index "$I/ont_cdna.pidx" --threads "$t" --long "$S/CTRL_01/R1.fq.gz" \
        -o "$o/x.sam" --out-phased-vcf "$o/p.vcf" --out-asj "$o/asj.tsv" ;;
    idx) "$bin" index --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --threads "$t" -o "$o/x.pidx" ;;
    idx_lowmem) "$bin" index --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --threads "$t" --low-mem -o "$o/x.pidx" ;;
    idx_vcf) "$bin" index --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --vcf "$P/CTRL_01/truth_variants.vcf" \
      --threads "$t" -o "$o/x.pidx" ;;
    cohort) cohort ;;
    smoke) # quick smoke suites; the data/raw inputs live in the cluster checkout
      # This cell compares results between releases; the timing gates of a quick run are not its business.
      local ng=()
      "$bin" --help 2>&1 | grep -q -- --no-gate && ng=(--no-gate)
      (cd "$o" && "$bin" smoke all --quick "${ng[@]}" --threads "$t" --repo-root "$REPO_ROOT" --output "$o/smoke.json") ;;
    *) echo "unknown cell $cell" >&2; return 2 ;;
  esac
}
{ hostname; md5sum "$bin"; date; } >"$side/$cell.log"
run >>"$side/$cell.log" 2>&1
echo $? >"$side/$cell.rc"
date >>"$side/$cell.log"
