#!/usr/bin/env bash
# usage: tl.sh STAGE GROUP  -> prints block summary
S="/mnt/c/Users/Dr. Bradshaw/AppData/Local/Temp/claude/C--Users-Dr--Bradshaw-desktop-code-kaggle/f4963f48-ddfa-4a02-be43-2febfd8acd9e/scratchpad"
R="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh"
bash "$R" work/dqi-study/timeline.py "$S/ev891.npz" "$S/live891.npz" $1 $2 > "$S/tl_$1_$2.txt"
bash "$R" work/dqi-study/blocks.py "$S/tl_$1_$2.txt"
