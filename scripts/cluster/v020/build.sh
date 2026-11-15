#!/usr/bin/env bash
# Build pulsar-cli from $V/src/<tag>.tar (git archive). Usage: sbatch build.sh <tag> [plain|v3]
#SBATCH -p short -c 16 --mem=32G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/logs/build_%x_%j.log
set -euo pipefail
V=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020
tag=$1; flav=${2:-plain}
src=$V/src/$tag-$flav; rm -rf "$src"; mkdir -p "$src"
tar -xmf "$V/src/$tag.tar" -C "$src"   # -m: fresh mtimes, scratch purge goes by mtime
export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$V/target-$tag-$flav
[[ $flav == v3 ]] && export RUSTFLAGS="-C target-cpu=x86-64-v3"
cd "$src" && cargo +1.99.1 build --release --locked -p pulsar-cli
md5sum "$CARGO_TARGET_DIR/release/pulsar"
