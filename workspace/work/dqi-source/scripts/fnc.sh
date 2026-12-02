#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source; n=$1; g=$2; shift 2; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_$n
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_$n $S/out/$n.kmb --nokmb --markstack FNCOUNT --guard $g "${args[@]}" 2>&1 | tail -1
rm -rf ~/dqi-source/w_$n
