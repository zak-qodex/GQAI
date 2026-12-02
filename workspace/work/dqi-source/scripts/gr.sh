#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
st=$1; g=$2; shift 2
for f in "$@"; do bash harness/run.sh work/dqi-source/scripts/group_runs.py ~/dqi-source/$f.kmx $st $g > work/dqi-source/out/gr_${f}_${st}_$g.txt; echo "$f $(wc -l < work/dqi-source/out/gr_${f}_${st}_$g.txt) runs"; done
