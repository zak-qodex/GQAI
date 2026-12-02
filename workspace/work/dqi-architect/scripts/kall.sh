K=~/vqcc/.venv/bin/kaggle
d=$1; tok=""
while :; do
  if [ -z "$tok" ]; then out=$($K datasets files $d --page-size 200 2>&1); else out=$($K datasets files $d --page-size 200 --page-token "$tok" 2>&1); fi
  echo "$out" | grep -v "Next Page Token" | tail -n +3
  tok=$(echo "$out" | grep "Next Page Token" | sed 's/Next Page Token = //')
  [ -z "$tok" ] && break
done
