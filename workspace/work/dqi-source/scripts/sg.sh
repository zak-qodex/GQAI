#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
st=$1; g=$2; shift 2
for f in "$@"; do bash harness/run.sh work/dqi-source/scripts/segs_g.py ~/dqi-source/$f.kmx $st $g > work/dqi-source/out/sg_${f}_${st}_$g.txt; echo "$f $(tail -1 work/dqi-source/out/sg_${f}_${st}_$g.txt)"; done
