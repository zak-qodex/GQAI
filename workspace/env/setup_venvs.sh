#!/usr/bin/env bash
# Second venv with the PyPI kickmix release, for parity checks against the bundled .so.
set -euo pipefail
UV=~/.local/bin/uv
cd ~/vqcc
[ -d .venv-pypi ] || $UV venv -q -p 3.13 .venv-pypi
$UV pip install -q -p .venv-pypi/bin/python numpy scipy pytest "kickmix==1.0.0"
.venv-pypi/bin/python -I -c "import kickmix,numpy,scipy;print('pypi kickmix',kickmix.__file__,numpy.__version__,scipy.__version__)"
cd qualtran && git log --oneline -8 -- kickmix
