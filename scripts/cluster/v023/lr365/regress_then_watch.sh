#!/bin/bash
# After the lr365f build: start the regression gate (adds its cmp job to the watch list), then the watcher.
S=/tmp/claude-1000/-home-bernt-popp-development-PULSAR/60c24d28-4755-4f14-8bdf-dedfb41ea0e3/scratchpad/lr365/s
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
until timeout 60 $S "sacct -X -n -j 31753597 -o State" | grep -q COMPLETED; do sleep 300; done
timeout 120 $S "echo ,31753615,31753616,31753617 >> $W/ids_lr365f.txt
  R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress; cd \$R/scripts_v022/regress
  out=\$(SBATCH_CONSTRAINT=broadwell ./run.sh \$R/bin/pulsar-8889a50 \$R/bin/pulsar-lr365f lrseed365); echo \"\$out\"
  cmp=\$(sed -n 's/.*cmp=\([0-9]*\).*/\1/p' <<<\"\$out\"); echo ,\$cmp >> $W/ids_lr365f.txt
  tr -d '\n' < $W/ids_lr365f.txt > $W/ids_lr365f.tmp && mv $W/ids_lr365f.tmp $W/ids_lr365f.txt; cat $W/ids_lr365f.txt"
exec /tmp/claude-1000/-home-bernt-popp-development-PULSAR/60c24d28-4755-4f14-8bdf-dedfb41ea0e3/scratchpad/lr365/watch.sh lr365f
