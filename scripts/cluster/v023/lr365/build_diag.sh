#!/usr/bin/env bash
#SBATCH -J lr365build -p short -c 16 --mem=32G -t 1:00:00 --exclude=hpc-cpu-43
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
rm -rf "$W/src/diag365"; mkdir -p "$W/src/diag365"
tar -xmf "$W/src/diag365.tar" -C "$W/src/diag365"
export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$W/target-diag
cd "$W/src/diag365" && cargo +1.99.1 build --release --locked -p pulsar-eval --example lr_seed_diag
cp "$CARGO_TARGET_DIR/release/examples/lr_seed_diag" "$W/bin/"
