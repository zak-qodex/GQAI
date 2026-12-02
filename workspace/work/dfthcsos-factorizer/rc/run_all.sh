#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
for rc in "9 39" "3 117" "4 88" "5 70" "6 58"; do
  set -- $rc
  bash work/dfthcsos-factorizer/jrun.sh work/dfthcsos-factorizer/screen_rc.py $1 $2 work/dfthcsos-factorizer/rc/r$1c$2.npz --iters 4000 > work/dfthcsos-factorizer/rc/r$1c$2.log 2>&1
done
