#!/bin/bash
d="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/datasets/$(echo $1 | tr / _)_"
d="${d%_}"; d="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/datasets/${1%%/*}__${1#*/}"
mkdir -p "$d"
~/vqcc/.venv/bin/kaggle datasets download "$1" -p "$d" --unzip 2>&1 | tail -2
ls -la "$d"
