K=~/vqcc/.venv/bin/kaggle
d=$1; out=$2; shift 2
mkdir -p "$out"
for f in "$@"; do $K datasets download $d -f "$f" -p "$out" -q >/dev/null 2>&1 || echo "fail $f"; done
cd "$out"; for z in *.zip; do [ -f "$z" ] && unzip -o -q "$z" && rm "$z"; done; ls -la
