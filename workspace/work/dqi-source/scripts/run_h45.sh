#!/usr/bin/env bash
S="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/work/dqi-source"
for h in "$@"; do bash "$S/scripts/build_patch.sh" h$h --patch "$S/patches/homog$h.py"; done
