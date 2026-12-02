#!/usr/bin/env bash
# bpg.sh NAME GUARD PATCH... : like bp.sh with a ceiling guard
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source
n=$1; g=$2; shift 2; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_$n
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_$n $S/out/$n.kmb --thr 891 --guard $g "${args[@]}" 2>&1 | tail -3
rm -rf ~/dqi-source/w_$n
[ -f $S/out/$n.kmb ] && KEEP=1 bash $S/scripts/eval.sh $n
