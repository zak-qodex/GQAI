"""SHA-256 manifest of the competition data package, checked against the extracted copy.

    python harness/hash_manifest.py      (plain Python; no kickmix needed)

Hashes the zip, every entry inside it, and the matching file in the extracted
directory, and writes env/data_manifest.json. Exits 1 on any mismatch or missing file.
"""

from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ZIP = ROOT / 'google-verifiable-quantum-circuit-compilation.zip'
EXTRACTED = ROOT / 'google-verifiable-quantum-circuit-compilation'


def sha256_stream(f) -> str:
    h = hashlib.sha256()
    for chunk in iter(lambda: f.read(1 << 20), b''):
        h.update(chunk)
    return h.hexdigest()


def main() -> None:
    with ZIP.open('rb') as f:
        manifest = {'zip': {'path': ZIP.name, 'size': ZIP.stat().st_size, 'sha256': sha256_stream(f)},
                    'entries': {}}
    ok = True
    with zipfile.ZipFile(ZIP) as z:
        for info in z.infolist():
            if info.is_dir():
                continue
            with z.open(info) as f:
                digest = sha256_stream(f)
            local = EXTRACTED / info.filename
            local_digest = sha256_stream(local.open('rb')) if local.is_file() else None
            match = local_digest == digest
            ok &= match
            manifest['entries'][info.filename] = {'size': info.file_size, 'sha256': digest,
                                                  'extracted_matches': match}
            if not match:
                print(f'MISMATCH {info.filename}: extracted={local_digest}', file=sys.stderr)
    manifest['all_match'] = ok
    out = ROOT / 'env' / 'data_manifest.json'
    out.write_text(json.dumps(manifest, indent=2))
    print(f"{len(manifest['entries'])} files, all match: {ok}; zip sha256 {manifest['zip']['sha256']}")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
