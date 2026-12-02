#!/usr/bin/env bash
# Read-only survey of the competition on Kaggle: leaderboard and public notebooks.
set -uo pipefail
K=~/vqcc/.venv/bin/kaggle
C=google-verifiable-quantum-circuit-compilation
OUT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/kaggle_survey"
mkdir -p "$OUT"
$K competitions leaderboard $C --show > "$OUT/leaderboard_top.txt" 2>&1
head -25 "$OUT/leaderboard_top.txt"
echo ===
for s in voteCount dateRun; do
  $K kernels list --competition $C --sort-by $s --page-size 100 --csv > "$OUT/kernels_by_$s.csv" 2>&1
done
wc -l "$OUT"/kernels_by_*.csv
head -40 "$OUT/kernels_by_voteCount.csv"
