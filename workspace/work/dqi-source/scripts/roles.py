"""dqi-source: register roles of Toffolis in a line range: counts of (control classes) -> target class, where a class
is 'w<word>' for syndrome qubits or 'p' for private. Also CX targets by class. Usage: roles.py FILE.kmx START END"""
import re, sys, collections
path, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
qre = re.compile(r'\bq(\d+)')
cls = lambda q: f'w{q // 12}' if q < 840 else 'p'
tof = collections.Counter(); cxt = collections.Counter(); privs = collections.Counter()
for i, line in enumerate(open(path)):
    if i < A: continue
    if i >= B: break
    op = line.split(maxsplit=1)[0] if line.strip() else ''
    qs = [int(q) for q in qre.findall(line)]
    if op in ('CCX', 'CCZ', 'CSWAP'):
        tof[(op, tuple(sorted(cls(q) for q in qs[:-1])), cls(qs[-1]))] += 1
        for q in qs:
            if q >= 840: privs[q] += 1
    elif op == 'CX':
        cxt[(cls(qs[0]), cls(qs[1]))] += 1
for k, v in tof.most_common(25): print('T', v, k)
print('CX', [(k, v) for k, v in cxt.most_common(20)])
print('private ids', len(privs), min(privs, default=None), max(privs, default=None))
