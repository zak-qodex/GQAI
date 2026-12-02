#!/usr/bin/env bash
# Download the dfthcsos starter kit (factorization trainer + eight baselines) into its own
# directory and hash it. Needs Kaggle credentials: ~/.kaggle/kaggle.json in WSL
# (chmod 600) or KAGGLE_USERNAME / KAGGLE_KEY in the environment.
set -euo pipefail
ROOT="/mnt/c/Users/Dr. Bradshaw/desktop/code/kaggle"
DEST="$ROOT/external/starter-kit"
KAGGLE=~/vqcc/.venv/bin/kaggle
mkdir -p "$DEST"
$KAGGLE datasets download -d sohier/verifiable-circuit-compilation-starter-kit -p "$DEST" --unzip
( cd "$DEST" && find . -type f -print0 | sort -z | xargs -0 sha256sum ) > "$ROOT/env/starter_kit_manifest.sha256"
wc -l "$ROOT/env/starter_kit_manifest.sha256"
# The competition's own file list, for checking the data package against Kaggle.
$KAGGLE competitions files google-verifiable-quantum-circuit-compilation | tee "$ROOT/env/competition_files.txt"
