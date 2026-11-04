#!/usr/bin/env bash
#SBATCH --job-name=pulsar-h9-cohort
#SBATCH --output=results/raw/slurm_h9_%j.out
#SBATCH --error=results/raw/slurm_h9_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00

set -euo pipefail

mkdir -p results/raw
export RAYON_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export RUSTFLAGS="-C target-cpu=native"

echo "[PULSAR H9] Building native release binary on $(hostname) (${RAYON_NUM_THREADS} threads)..."
cargo build --locked --release -p pulsar-cli

echo "[PULSAR H9] Running 20-sample whole-genome GRCh38 + GENCODE v46 + GIAB HG002 v4.2.1 benchmark..."
./target/release/pulsar smoke h9
