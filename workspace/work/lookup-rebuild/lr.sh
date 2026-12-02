#!/usr/bin/env bash
# Run a script with the lookup-rebuild venv (numba, python-sat) plus the harness PYTHONPATH.
set -euo pipefail
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
DATA="$ROOT/google-verifiable-quantum-circuit-compilation"
export VQCC_ROOT="$ROOT" VQCC_DATA="$DATA"
export PYTHONPATH="$DATA/kickmix:$DATA/verifiers:$ROOT/harness"
export NUMBA_CACHE_DIR=~/vqcc/numba-cache-lr
cd "$ROOT"
exec ~/vqcc/.venv-lr/bin/python "$@"
