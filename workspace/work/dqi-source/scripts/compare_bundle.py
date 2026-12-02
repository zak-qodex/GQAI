"""Compare the new ahoirg bundle file by file with the pins and with dqi-architect's extracted tree."""
import hashlib, json, sys
from pathlib import Path
bundle = json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
old = Path(sys.argv[2])
print('schema', bundle['schema'], 'candidate', bundle['candidate'], 'expected', bundle['expected_native_sha256'])
print('counts', bundle['source_count'], bundle['input_count'], bundle['helper_count'], len(bundle['files']))
print('top-level keys', sorted(k for k in bundle if k != 'files'))
same = diff = missing = badpin = 0
for name, pin in bundle['files'].items():
    data = pin['text'].encode('utf-8')
    h = hashlib.sha256(data).hexdigest()
    if h != pin['sha256'] or len(data) != pin['bytes']:
        badpin += 1; print('BADPIN', name)
    p = old / name
    if not p.is_file():
        missing += 1; print('NEW', name); continue
    if hashlib.sha256(p.read_bytes()).hexdigest() == h: same += 1
    else: diff += 1; print('CHANGED', name)
extra = [p.relative_to(old).as_posix() for p in old.rglob('*') if p.is_file() and p.relative_to(old).as_posix() not in bundle['files']]
print(f'same {same} changed {diff} new {missing} badpin {badpin}; files only in old tree: {len(extra)}', extra[:10])
