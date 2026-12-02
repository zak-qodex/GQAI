#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source; n=$1; g=$2; shift 2; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_$n
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_$n $S/out/$n.kmb --nokmb --markstack STAGEMAX --guard $g "${args[@]}" 2>&1 | tail -1
rm -rf ~/dqi-source/w_$n
python3 - "$S/out/$n.receipt.json" <<'PY'
import json, sys
r = json.load(open(sys.argv[1])); print('stage max', r['stage_max_alloc'])
for d in r['fn_max_alloc']:
    if d['stage'] in ('extract', 'synthesis'): print(d['max'], d['stage'], d['fn'])
PY
