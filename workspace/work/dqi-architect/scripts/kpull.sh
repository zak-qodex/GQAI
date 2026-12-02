K=~/vqcc/.venv/bin/kaggle
OUT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/work/dqi-architect/ext/nb"
for ref in "$@"; do d="$OUT/${ref//\//__}"; mkdir -p "$d"; $K kernels pull "$ref" -p "$d" >/dev/null 2>&1 && echo "ok $ref" || echo "FAIL $ref"; done
