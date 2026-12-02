#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
f=$1; shift
while [ $# -ge 2 ]; do echo "== $f $1 $2"; bash harness/run.sh work/dqi-source/scripts/roles.py ~/dqi-source/$f.kmx $1 $2; shift 2; done
