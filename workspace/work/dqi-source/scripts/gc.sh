#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
st=$1; shift
for f in "$@"; do echo "== $f $st"; bash harness/run.sh work/dqi-source/scripts/group_census.py ~/dqi-source/$f.kmx $st > work/dqi-source/out/gc_${f}_$st.txt; done
paste work/dqi-source/out/gc_$1_$st.txt work/dqi-source/out/gc_$2_$st.txt | head -24
