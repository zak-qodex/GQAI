#!/bin/bash
cd "$(dirname "$0")"
for s in 1 2 3 4; do python3 $1 $2 $s > log_${1%.py}_$s.txt 2>&1 & done; wait
