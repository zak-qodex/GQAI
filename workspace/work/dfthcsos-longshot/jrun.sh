#!/usr/bin/env bash
# Run a jax script on 8 pinned cores with the competition data and starter kit on the path.
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
export DFTHC_DATA="$ROOT/google-verifiable-quantum-circuit-compilation"
export DFTHC_STARTER="$ROOT/external/starter-kit/starter_kit"
export XLA_FLAGS="--xla_force_host_platform_device_count=1"
export OMP_NUM_THREADS=${NT:-6} OPENBLAS_NUM_THREADS=${NT:-6} MKL_NUM_THREADS=${NT:-6} JAX_PLATFORMS=cpu
export PYTHONPATH="$DFTHC_DATA/kickmix:$DFTHC_DATA/verifiers:$ROOT/harness"
cd "$ROOT"
exec taskset -c ${CORES:-16-23} ~/vqcc/.venv/bin/python "$@"
