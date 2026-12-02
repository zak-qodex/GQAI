#!/usr/bin/env bash
# dqi-source: mean-T profile (2048 shots, uncertified diagnostics). eval.sh NAME... (work/dqi-source/out/NAME.kmb)
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
D=${D:-1}
for n in "$@"; do
  echo "== $n"
  bash harness/run.sh work/dqi-source/scripts/to_kmx.py work/dqi-source/out/$n.kmb ~/dqi-source/$n.kmx
  bash harness/run.sh work/dqi-source/scripts/profile_stages.py ~/dqi-source/$n.kmx 2048 11 work/dqi-source/out/prof${D}_$n.json $D
  [ -n "$KEEP" ] || rm -f ~/dqi-source/$n.kmx
done
