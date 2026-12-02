#!/usr/bin/env bash
cd "/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
[ -f ~/dqi-source/pub891.kmx ] || cp "/mnt/c/Users/Dr. Bradshaw/AppData/Local/Temp/claude/C--Users-Dr--Bradshaw-desktop-code-kaggle/f4963f48-ddfa-4a02-be43-2febfd8acd9e/scratchpad/pub891.kmx" ~/dqi-source/pub891.kmx
D=${D:-2}
for f in "$@"; do echo "== $f"; bash harness/run.sh work/dqi-source/scripts/profile_stages.py ~/dqi-source/$f.kmx 2048 11 work/dqi-source/out/prof${D}_$f.json $D; done
