#!/bin/bash
# usage: par4b.sh tag script args...  (4 seeds, seed appended last)
cd "$(dirname "$0")"
tag=$1; shift
for s in 1 2 3 4; do python3 "$@" $((s+${SEEDOFF:-0})) > log_${tag}_$s.txt 2>&1 & done; wait
