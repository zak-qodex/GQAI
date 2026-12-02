"""dqi-source: ordered runs inside one node group of a stage. A run = maximal span with the same full mark path;
reports Toffolis, CX, HMR, CZ, allocs-implied qubit ids (min/max private id touched), first line.
Usage: group_runs.py FILE.kmx STAGE GROUP"""
import re, sys, collections
path, stage, G = sys.argv[1], sys.argv[2], int(sys.argv[3])
qre = re.compile(r'\bq(\d+)')
stack = []; g = -1; runs = []; cur = None
for i, line in enumerate(open(path)):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if not stack or stack[0] != stage: continue
    qs = [int(q) for q in qre.findall(line)]
    if op in ('CCX', 'CCZ', 'CSWAP'):
        ws = [q // 12 for q in qs if q < 840]
        if ws: g = max(ws) // 4
    if g != G: continue
    key = '/'.join(stack[1:]) or '-'
    if cur is None or cur['k'] != key:
        cur = dict(k=key, line=i, c=collections.Counter(), priv=set()); runs.append(cur)
    cur['c'][op] += 1
    cur['priv'].update(q for q in qs if q >= 840)
for r in runs:
    c = r['c']
    print(f"{r['line']:9d} T{c['CCX']+c['CCZ']+c['CSWAP']:5d} cx{c['CX']:5d} hmr{c['HMR']:4d} cz{c['CZ']:4d} sw{c['SWAP']+c['CSWAP']:4d} priv{len(r['priv']):3d}  {r['k']}")
