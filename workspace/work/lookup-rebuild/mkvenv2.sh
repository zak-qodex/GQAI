set -e
cd ~/vqcc
~/.local/bin/uv pip install --python .venv-lr/bin/python pycryptosat
.venv-lr/bin/python -c "import pycryptosat; print('pycryptosat', pycryptosat.__version__)"
