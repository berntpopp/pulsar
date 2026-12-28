#!/usr/bin/env bash
# Build pulsar-cli from $R/src/<tag>.tar (`git archive -o <tag>.tar <tag>`, copied there). Usage: sbatch build.sh <tag>
#   -> $R/bin/pulsar-<tag>
#SBATCH -p short -c 16 --mem=32G -t 1:00:00 --exclude=hpc-cpu-43,hpc-cpu-3 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress/logs/build_%j.log
set -euo pipefail
R=${PULSAR_REGRESS_OUT:-/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress}
tag=$1 src=$R/src/$1
rm -rf "$src"; mkdir -p "$src" "$R/bin"
tar -xmf "$R/src/$tag.tar" -C "$src" # -m: fresh mtimes, scratch purge goes by mtime
export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$R/target-$tag
cd "$src" && cargo +1.99.1 build --release --locked -p pulsar-cli
cp "$CARGO_TARGET_DIR/release/pulsar" "$R/bin/pulsar-$tag" && md5sum "$R/bin/pulsar-$tag"
