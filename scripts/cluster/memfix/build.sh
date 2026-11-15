#!/usr/bin/env bash
# Build pulsar-cli from $M/src/<tag>.tar (git archive). Usage: sbatch build.sh <tag>
#SBATCH -p short -c 16 --mem=32G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/build_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
tag=$1 src=$M/src/$1
rm -rf "$src"; mkdir -p "$src" "$M/bin"
tar -xmf "$M/src/$tag.tar" -C "$src" # -m: fresh mtimes, scratch purge goes by mtime
export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$M/target-$tag
cd "$src" && cargo +1.99.1 build --release --locked -p pulsar-cli
cp "$CARGO_TARGET_DIR/release/pulsar" "$M/bin/pulsar-$tag" && md5sum "$M/bin/pulsar-$tag"
