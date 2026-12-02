#!/usr/bin/env bash
# Build kickmix from the pinned Qualtran checkout inside an Ubuntu 24.04 container
# (same toolchain family as the bundled .so: GCC 13.3, Python 3.13).
set -euo pipefail
mkdir -p ~/vqcc/wheels
docker run --rm -v ~/vqcc/qualtran/kickmix:/src:ro -v ~/vqcc/wheels:/out python:3.13-bookworm bash -c '
  set -e; cp -r /src /build; cd /build
  pip -q install build pybind11==2.12.0 setuptools wheel
  python -m build -q --wheel --outdir /out . 2>&1 | tail -3
  gcc --version | head -1'
ls -la ~/vqcc/wheels
