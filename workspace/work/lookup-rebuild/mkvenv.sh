set -e
cd ~/vqcc
~/.local/bin/uv venv --python 3.13 .venv-lr
~/.local/bin/uv pip install --python .venv-lr/bin/python numpy numba python-sat
.venv-lr/bin/python -c "import numba, numpy; print('numba', numba.__version__, 'numpy', numpy.__version__)"
