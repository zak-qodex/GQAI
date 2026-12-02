K=~/vqcc/.venv/bin/kaggle
for d in "$@"; do echo "== $d"; $K datasets files $d 2>&1 | head -60; done
