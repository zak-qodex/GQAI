#!/usr/bin/env bash
# dqi-source: build with patches. build_patch.sh NAME [extra build_trace args...]
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
n=$1; shift
rm -rf ~/dqi-source/w_$n
bash harness/run.sh work/dqi-source/scripts/build_trace.py work/dqi-source/gen/dqi-source-bundle.json ~/dqi-source/w_$n work/dqi-source/out/$n.kmb --thr 891 "$@" 2>&1 | tail -4
rm -rf ~/dqi-source/w_$n
