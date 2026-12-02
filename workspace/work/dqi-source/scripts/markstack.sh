#!/usr/bin/env bash
# markstack.sh NAME MARK [patch args...]: build without writing kmb, record stacks of b.mark(MARK)
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
n=$1; m=$2; shift 2
rm -rf ~/dqi-source/w_$n
bash harness/run.sh work/dqi-source/scripts/build_trace.py work/dqi-source/gen/dqi-source-bundle.json ~/dqi-source/w_$n work/dqi-source/out/$n.kmb --nokmb --markstack "$m" "$@" 2>&1 | tail -2
rm -rf ~/dqi-source/w_$n
