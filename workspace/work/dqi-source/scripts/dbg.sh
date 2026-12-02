#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source; n=$1; g=$2; shift 2; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_$n
DQS_DEBUG=1 bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_$n $S/out/$n.kmb --nokmb --guard $g "${args[@]}" 2>&1 | grep -E "dqs|Error|Traceback|assert" > $S/out/$n.debug.txt; grep -c . $S/out/$n.debug.txt
rm -rf ~/dqi-source/w_$n
