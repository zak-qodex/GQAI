#!/usr/bin/env bash
# par4.sh SCRIPT ARGS... : run 4 copies with --seed0 1..4 in parallel (lr venv)
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
for s in 1 2 3 4; do bash work/lookup-rebuild/lr.sh "$@" --seed0 $s & done; wait
