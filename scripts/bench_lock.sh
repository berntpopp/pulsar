#!/usr/bin/env bash
# usage: scripts/bench_lock.sh <cmd...> — serialises benchmarks machine-wide and waits until no rustc build is running.
set -euo pipefail
exec 9>/tmp/pulsar-bench.lock
flock 9
while pgrep -u "$UID" -f '[r]ustc' >/dev/null; do sleep 2; done
"$@"
