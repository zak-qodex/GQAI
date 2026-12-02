#!/usr/bin/env bash
# x.sh SCRIPT [args]: run work/dqi-source/scripts/SCRIPT via harness; @name -> ~/dqi-source/name.kmx
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
s=$1; shift; args=()
for a in "$@"; do if [[ $a == @* ]]; then args+=("$HOME/dqi-source/${a#@}.kmx"); else args+=("$a"); fi; done
bash harness/run.sh "work/dqi-source/scripts/$s" "${args[@]}"
