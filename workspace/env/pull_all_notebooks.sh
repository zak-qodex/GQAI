#!/usr/bin/env bash
# Pull the source of every public notebook in the competition into external/nb_<date>/<owner>__<slug>/.
set -uo pipefail
K=~/vqcc/.venv/bin/kaggle
COMP=google-verifiable-quantum-circuit-compilation
OUT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/nb_$(date +%F)_all"
mkdir -p "$OUT"
LIST="$OUT/_kernels.csv"
: > "$LIST"
page=1
while :; do
  chunk=$($K kernels list --competition "$COMP" --page-size 100 -p "$page" --sort-by dateRun --csv 2>&1)
  rows=$(printf '%s\n' "$chunk" | tail -n +2 | grep -c ',' || true)
  [ "$page" = 1 ] && printf '%s\n' "$chunk" | head -1 >> "$LIST"
  [ "$rows" -eq 0 ] && break
  printf '%s\n' "$chunk" | tail -n +2 >> "$LIST"
  echo "page $page: $rows kernels"
  page=$((page+1))
  [ "$page" -gt 50 ] && break
done
n=0; fail=0
tail -n +2 "$LIST" | cut -d, -f1 | sort -u | while read -r ref; do
  [ -z "$ref" ] && continue
  d="$OUT/${ref//\//__}"; mkdir -p "$d"
  if $K kernels pull "$ref" -p "$d" -m > "$d/_pull.log" 2>&1; then echo "ok   $ref"; else echo "FAIL $ref: $(tail -1 "$d/_pull.log")"; fi
done
echo "done -> $OUT"
