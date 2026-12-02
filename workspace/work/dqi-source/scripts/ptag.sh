#!/usr/bin/env bash
# ptag.sh NAME GUARD STAGES PATCH... : FNTAG build -> kmx -> per-function mean profile
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
S=work/dqi-source; n=$1; g=$2; st=$3; shift 3; args=()
for p in "$@"; do args+=(--patch "$S/patches/$p.py"); done
rm -rf ~/dqi-source/w_tag
bash harness/run.sh $S/scripts/build_trace.py $S/gen/dqi-source-bundle.json ~/dqi-source/w_tag ~/dqi-source/tag_$n.kmb --markstack FNTAG --guard $g "${args[@]}" 2>&1 | tail -1
rm -rf ~/dqi-source/w_tag
bash harness/run.sh $S/scripts/to_kmx.py ~/dqi-source/tag_$n.kmb ~/dqi-source/tag_$n.kmx && rm -f ~/dqi-source/tag_$n.kmb
bash harness/run.sh $S/scripts/profile_tag.py ~/dqi-source/tag_$n.kmx 2048 $st $S/out/ptag_$n.json
