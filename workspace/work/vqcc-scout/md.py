import json, sys, pathlib
for p in sys.argv[1:]:
    nb = json.load(open(p, encoding='utf-8'))
    out = []
    for c in nb.get('cells', []):
        src = ''.join(c.get('source', []))
        if c['cell_type'] == 'markdown':
            out.append('# ---- [markdown]\n' + src)
        else:
            out.append('# ---- [code] (%d chars)\n' % len(src) + (src if len(src) < 6000 else src[:3000] + '\n...[truncated]...\n' + src[-2000:]))
    q = pathlib.Path(p).with_suffix('.md.txt')
    q.write_text('\n'.join(out), encoding='utf-8')
    print(q, len('\n'.join(out)))
