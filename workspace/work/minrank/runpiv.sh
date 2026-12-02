#!/usr/bin/env bash
# run mrnb improve on 4 instances in parallel: runpiv.sh DIR SECONDS TAG g1 g2 g3 g4
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
cd "$ROOT"
D=$1; S=$2; T=$3; shift 3
for g in "$@"; do
  bash work/lookup-rebuild/lr.sh work/minrank/mrnb.py work/minrank/$D/g$g.txt improve $S 1$g > work/minrank/logs/${T}_$g.log 2>&1 &
done
wait
for g in "$@"; do echo "g$g: $(cut -c1-70 work/minrank/logs/${T}_$g.log | tr '\n' '|')"; done
