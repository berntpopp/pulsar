#!/usr/bin/env bash
# sbatch build_abl.sh <tag>: $W/src/<tag>.tar (git archive) -> $W/bin/pulsar-<tag>
#SBATCH -J lr365build -p short -c 16 --mem=32G -t 1:00:00 --exclude=hpc-cpu-43
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365 t=${1:?tag}
rm -rf "$W/src/$t"; mkdir -p "$W/src/$t"
tar -xmf "$W/src/$t.tar" -C "$W/src/$t"
export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$W/target-diag
cd "$W/src/$t" && cargo +1.99.1 build --release --locked -p pulsar-cli
cp "$CARGO_TARGET_DIR/release/pulsar" "$W/bin/pulsar-$t" && md5sum "$W/bin/pulsar-$t"
