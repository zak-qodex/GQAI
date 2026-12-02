#!/usr/bin/env bash
# Run a Python command inside WSL with a chosen kickmix build.
#   KICKMIX=bundled (default) | pypi | source
#   harness/run.sh <script.py> [args...]      (paths relative to the project root)
# The bundled .so is the competition's scoring build; pypi is kickmix==1.0.0;
# source is the wheel built from the pinned Qualtran commit (env/PINS.md).
set -euo pipefail
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
DATA="$ROOT/google-verifiable-quantum-circuit-compilation"
export VQCC_ROOT="$ROOT" VQCC_DATA="$DATA"
case "${KICKMIX:-bundled}" in
  bundled) PY=~/vqcc/.venv/bin/python;        export PYTHONPATH="$DATA/kickmix:$DATA/verifiers:$ROOT/harness" ;;
  pypi)    PY=~/vqcc/.venv-pypi/bin/python;   export PYTHONPATH="$DATA/verifiers:$ROOT/harness" ;;
  source)  PY=~/vqcc/.venv-source/bin/python; export PYTHONPATH="$DATA/verifiers:$ROOT/harness" ;;
  *) echo "unknown KICKMIX=$KICKMIX" >&2; exit 2 ;;
esac
cd "$ROOT"
exec "$PY" "$@"
