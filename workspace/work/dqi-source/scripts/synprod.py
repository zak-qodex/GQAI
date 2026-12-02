"""dqi-source: Toffolis inside a stage whose qubits are all syndrome qubits (no private), grouped into runs by
(control word set, target word). Usage: synprod.py FILE.kmx STAGE"""
import re, sys, collections
path, stage = sys.argv[1], sys.argv[2]
qre = re.compile(r'\bq(\d+)')
stack = []; runs = []; cur = None; n_all = 0
for i, line in enumerate(open(path)):
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op == 'INFO_TAG':
        t = line.split('"')[1]
        if t.startswith('@enter:'): stack.append(t[7:])
        elif t.startswith('@exit:'): stack.pop()
        continue
    if not stack or stack[0] != stage or op not in ('CCX', 'CCZ', 'CSWAP'): continue
    n_all += 1
    qs = [int(q) for q in qre.findall(line)]
    if max(qs) >= 840: continue
    key = (tuple(sorted({q // 12 for q in qs[:-1]})), qs[-1] // 12)
    if cur is None or cur['key'][1] != key[1] or i - cur['last'] > 20000:
        cur = dict(line=i, key=key, T=0, last=i, cw=set()); runs.append(cur)
    cur['T'] += 1; cur['last'] = i; cur['cw'].update(key[0])
for r in runs: print(f"{r['line']:9d} T{r['T']:4d} target w{r['key'][1]} (group {r['key'][1]//4}) controls {sorted(r['cw'])}")
print('all-syndrome toffolis', sum(r['T'] for r in runs), 'of', n_all)
