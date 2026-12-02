#!/usr/bin/env bash
# Download the source (not outputs) of selected public notebooks, each into its own directory.
set -uo pipefail
K=~/vqcc/.venv/bin/kaggle
OUT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/notebooks"
mkdir -p "$OUT"
for ref in \
  metric/google-quantum-ai-metric \
  sohier/verifiable-circuit-compilation-starter \
  somejoint/quantum-circuits-24-18-local-gm-892-qubit-dqi \
  alexchilton/24-18-lb-verified-three-task-portfolio \
  yoyobar/lb-22-99-invsqrt-101-62-qubits \
  busyaprime/lb-23-91003-exact-dqi-rewrites-at-892-qubits \
  ahmedberatozer/quantum-ai-df-thc-group-compression \
  kirilltym/quantum-circuits-exact-gauge-5-word-qrom \
  lightningv08/bezout-schur-5-word-qrom \
  dmitriigluzdov/quantum-circuit-compilation-from-source \
  sigmaborov/22-85569-lb-exact-gauge-search \
  rudrabhaskar/highest-public-score-direct-polynomial-phasing \
  heliosli/the-dataset-is-public-now-enjoy ; do
  d="$OUT/${ref//\//__}"; mkdir -p "$d"
  $K kernels pull "$ref" -p "$d" -m > "$d/_pull.log" 2>&1 && echo "ok   $ref" || echo "FAIL $ref: $(tail -1 "$d/_pull.log")"
done
