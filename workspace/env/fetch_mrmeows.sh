#!/usr/bin/env bash
# Download the public open-circuit generator dataset (Apache-2.0) into its own directory. Data only; not run.
set -euo pipefail
D="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle/external/datasets/mrmeows__qcc-1375-open-circuits"
mkdir -p "$D"
~/vqcc/.venv/bin/kaggle datasets download -d mrmeows/qcc-1375-open-circuits -p "$D" --unzip 2>&1 | tail -2
( cd "$D" && find . -type f | sort | head -60 && find . -type f -name '*.py' | xargs wc -l | tail -1 )
