"""Flatten each downloaded .ipynb into a .txt of its markdown and code cells (data only; nothing runs)."""
import json, pathlib, sys
for nb in pathlib.Path(sys.argv[1]).rglob('*.ipynb'):
    cells = json.loads(nb.read_text(encoding='utf-8')).get('cells', [])
    out = []
    for c in cells:
        out.append(f"# ---- [{c.get('cell_type')}]")
        out.append(''.join(c.get('source', [])))
    nb.with_suffix('.txt').write_text('\n'.join(out), encoding='utf-8')
    print(nb.parent.name, len(cells), 'cells')
