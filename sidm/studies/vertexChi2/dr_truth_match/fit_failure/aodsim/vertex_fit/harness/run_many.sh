#!/bin/bash
# usage: run_many.sh CMSSW_AREA HARNESS_DIR name1 name2 ... : refits of HARNESS_DIR/out/in_<name>.txt into
# HARNESS_DIR/out/h/<name>_pairs.tsv, at most 4 at a time
H=$(cd "$(dirname "$0")" && pwd)
CM=$1; cd $2/out; shift 2
n=0
for nm in "$@"; do
  bash $H/harness.sh $CM $PWD/h $PWD/in_$nm.txt $nm prod:full:10:0.01:0 &
  n=$((n+1)); if [ $n -ge 4 ]; then wait; n=0; fi
done
wait
echo ALL-DONE
