#!/usr/bin/env bash
# usage: scripts/bench_lock.sh <cmd...> — serialises benchmarks and waits until no rustc build is running.
set -euo pipefail
uid="${UID:-$(id -u)}"
[ -e /tmp/pulsar-bench.lock ] || (umask 000 && : >> /tmp/pulsar-bench.lock)
exec 9</tmp/pulsar-bench.lock
flock 9
while pgrep -u "$uid" -x rustc >/dev/null; do sleep 2; done
"$@"
