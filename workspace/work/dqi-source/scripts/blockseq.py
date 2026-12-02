"""dqi-source: ordered Toffoli blocks in a line range: block = maximal run with the same target class;
prints count, control classes, target class, HMR/R count since previous block, and the private ids used.
Class: wN for syndrome word N, pK for private qubit id K grouped by 12 (p840.. etc).
Usage: blockseq.py FILE.kmx START END"""
import re, sys, collections
path, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
qre = re.compile(r'\bq(\d+)')
def cls(q): return f'w{q // 12}' if q < 840 else f'p{(q - 840) // 12}'
cur = None; blocks = []; ev = collections.Counter()
for i, line in enumerate(open(path)):
    if i < A: continue
    if i >= B: break
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    if op in ('HMR', 'R', 'CZ', 'CX', 'SWAP', 'X', 'Z'): ev[op] += 1; continue
    if op not in ('CCX', 'CCZ', 'CSWAP'): continue
    qs = [int(q) for q in qre.findall(line)]
    t = cls(qs[-1]) if op != 'CCZ' else 'phase'
    if cur is None or cur['t'] != t:
        cur = dict(line=i, t=t, n=0, c=collections.Counter(), ev=dict(ev)); blocks.append(cur); ev.clear()
    cur['n'] += 1; cur['c'].update(cls(q) for q in qs[:-1])
for b in blocks:
    ctl = ' '.join(f'{k}:{v}' for k, v in sorted(b['c'].items()))
    e = ' '.join(f'{k}{v}' for k, v in sorted(b['ev'].items()) if k in ('HMR', 'R', 'CZ'))
    print(f"{b['line']:9d} T{b['n']:4d} -> {b['t']:5s} ctl[{ctl}] {e}")
