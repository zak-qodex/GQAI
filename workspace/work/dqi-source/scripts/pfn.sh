#!/usr/bin/env bash
# pfn.sh NAME GUARD STAGES PATCH... : FNCOUNT build (no kmb), then per-function mean profile on ~/dqi-source/NAME.kmx
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source; n=$1; g=$2; st=$3; shift 3; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_fn
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_fn $S/out/fn_$n.kmb --nokmb --markstack FNCOUNT --guard $g "${args[@]}" 2>&1 | tail -1
rm -rf ~/dqi-source/w_fn
bash harness/run.sh $S/scripts/profile_fn.py ~/dqi-source/$n.kmx $S/out/fn_$n.fnseq.json 2048 $st $S/out/pfn_$n.json
