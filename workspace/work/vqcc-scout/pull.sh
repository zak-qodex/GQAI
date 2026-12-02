#!/bin/bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/notebooks"
for ref in "$@"; do
  d="${ref%%/*}__${ref#*/}"
  [ -d "$d" ] && continue
  mkdir -p "$d"
  ~/vqcc/.venv/bin/kaggle kernels pull "$ref" -p "$d" -m > "$d/_pull.log" 2>&1
  echo "$ref: $(tail -1 $d/_pull.log)"
done
