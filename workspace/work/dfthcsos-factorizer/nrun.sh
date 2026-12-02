#!/usr/bin/env bash
# numpy job on 4 pinned cores with the pipeline paths
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
export DFTHC_DATA="$ROOT/google-verifiable-quantum-circuit-compilation"
export DFTHC_STARTER="$ROOT/external/starter-kit/starter_kit"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 JAX_PLATFORMS=cpu
export PYTHONPATH="$DFTHC_DATA/kickmix:$DFTHC_DATA/verifiers:$ROOT/harness"
cd "$ROOT"
exec taskset -c ${CORES:-12-15} ~/vqcc/.venv/bin/python "$@"
