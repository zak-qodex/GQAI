#!/usr/bin/env bash
# dqi-source: build the generator at several ceiling guards (sequential, one process at a time).
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
for g in "$@"; do
  rm -rf ~/dqi-source/g$g
  bash harness/run.sh work/dqi-source/scripts/build_trace.py work/dqi-source/gen/dqi-source-bundle.json ~/dqi-source/g$g work/dqi-source/out/guard$g.kmb --guard $g --thr 889 2>&1 | tail -3
  rm -rf ~/dqi-source/g$g
done
