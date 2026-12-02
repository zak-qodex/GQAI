"""Pull per-benchmark ratio claims from notebook markdown and saved outputs (data only)."""
import json, pathlib, re, sys
pat = re.compile(r'(invsqrt|dqi|dfthcsos)[^\n]{0,60}?(\d+\.\d+)\s*[x×]|(improvement_over_baseline|ratio)[^\n]{0,40}?(\d+\.\d+)', re.I)
for nb in sorted(pathlib.Path(sys.argv[1]).rglob('*.ipynb')):
    text = []
    for c in json.loads(nb.read_text(encoding='utf-8')).get('cells', []):
        if c.get('cell_type') == 'markdown':
            text.append(''.join(c.get('source', [])))
        for o in c.get('outputs', []):
            text.append(''.join(o.get('text', [])) + ''.join(o.get('data', {}).get('text/plain', [])))
    hits = sorted({m.group(0)[:90] for m in pat.finditer('\n'.join(text))})[:8]
    print(f'== {nb.parent.name}'); [print('  ', h.replace('\n', ' ')) for h in hits]
