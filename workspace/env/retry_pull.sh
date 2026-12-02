#!/usr/bin/env bash
# Retry rate-limited pulls in a nb_*_all directory, slowly, with backoff.
set -uo pipefail
K=~/vqcc/.venv/bin/kaggle
OUT="$1"
cd "$OUT"
for d in */; do
  d="${d%/}"
  grep -q "rate limited" "$d/_pull.log" 2>/dev/null || continue
  ref="${d%%__*}/${d#*__}"
  for attempt in 1 2 3 4 5 6; do
    $K kernels pull "$ref" -p "$d" -m > "$d/_pull.log" 2>&1
    if grep -q "rate limited" "$d/_pull.log"; then sleep $((30*attempt)); else break; fi
  done
  echo "$ref: $(tail -1 "$d/_pull.log")"
  sleep 2
done
echo "remaining rate-limited: $(grep -l 'rate limited' */_pull.log | wc -l)"
