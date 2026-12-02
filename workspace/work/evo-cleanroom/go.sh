#!/usr/bin/env bash
# go.sh BUILDER NAME "note" PARENT [cfg...]
set -e
B=$1; N=$2; NOTE=$3; P=$4; shift 4
R="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh"
bash "$R" work/evo-cleanroom/$B work/evo-cleanroom/cand/$N.kmb "$@"
if [ -n "$P" ]; then PA="--parent $P"; else PA=""; fi
bash "$R" harness/evo/eval_invsqrt.py work/evo-cleanroom/cand/$N.kmb --island cleanroom --note "$NOTE" $PA
