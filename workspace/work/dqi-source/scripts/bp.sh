#!/usr/bin/env bash
# bp.sh NAME PATCH... : build with patches (from work/dqi-source/patches), then mean-T profile (2048 shots)
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source
n=$1; shift; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_$n
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_$n $S/out/$n.kmb --thr 892 "${args[@]}" 2>&1 | tail -3
rm -rf ~/dqi-source/w_$n
[ -f $S/out/$n.kmb ] && KEEP=1 bash $S/scripts/eval.sh $n
