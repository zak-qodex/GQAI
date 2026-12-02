K=~/vqcc/.venv/bin/kaggle
for u in "$@"; do echo "== $u"; $K datasets list --user $u --page-size 100 2>&1 | head -60; done
