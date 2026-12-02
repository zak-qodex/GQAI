#!/usr/bin/env bash
# Import the bundled kickmix.so in the project venv and print versions.
set -euo pipefail
D="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/google-verifiable-quantum-circuit-compilation"
cd "$D/verifiers"
PYTHONPATH="$D/kickmix" ~/vqcc/.venv/bin/python - <<'PY'
import sys, kickmix as km, numpy, scipy
print("python", sys.version.split()[0], "numpy", numpy.__version__, "scipy", scipy.__version__)
print("kickmix", getattr(km, "__version__", "?"), km.__file__)
print([n for n in dir(km) if not n.startswith("_")])
PY
