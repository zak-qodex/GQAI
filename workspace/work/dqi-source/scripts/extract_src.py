"""Extract the bundle (our copy) to a directory for import-only tests. Usage: extract_src.py BUNDLE DIR"""
import hashlib, json, sys
from pathlib import Path, PurePosixPath
bundle = json.loads(Path(sys.argv[1]).read_text(encoding='utf-8')); work = Path(sys.argv[2]).expanduser().resolve()
work.mkdir(parents=True, exist_ok=False)
for name, pin in bundle['files'].items():
    rel = PurePosixPath(name); assert not rel.is_absolute() and '..' not in rel.parts
    data = pin['text'].encode('utf-8'); assert hashlib.sha256(data).hexdigest() == pin['sha256']
    (work / name).parent.mkdir(parents=True, exist_ok=True); (work / name).write_bytes(data)
print('ok', len(bundle['files']))
