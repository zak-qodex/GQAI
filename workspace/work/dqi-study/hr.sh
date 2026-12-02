S="/mnt/c/Users/Dr. Bradshaw/AppData/Local/Temp/claude/C--Users-Dr--Bradshaw-desktop-code-kaggle/f4963f48-ddfa-4a02-be43-2febfd8acd9e/scratchpad"
R="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/harness/run.sh"
P=${P:-headruns.py}
for a in "$@"; do bash "$R" work/dqi-study/$P "$S/ev891.npz" "$S/live891.npz" ${a%:*} ${a#*:}; done
