#!/bin/bash
# usage: multi.sh "cmd1" "cmd2" ...   each run in background in this dir, outputs to log_multi_N.txt
cd "$(dirname "$0")"
i=0
for c in "$@"; do i=$((i+1)); bash -c "$c" > log_multi_$i.txt 2>&1 & done; wait
for j in $(seq 1 $i); do echo "== $j"; tail -2 log_multi_$j.txt | cut -c1-300; done
