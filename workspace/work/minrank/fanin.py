"""Print the AND/CX skeleton of the lookup: per AND its target, and CX between work wires
(not the operand sandwiches: CX pairs that are undone right after are folded)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lookup-rebuild'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'evo-lineage'))
from bitsim import parse
lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
ins = parse(lines)
A0, B0 = 261, 14106
seq = []
k = 0
for n in range(A0, B0):
    o, q, b, c = ins[n]
    if o == 'CCX':
        seq.append(('AND', n + 1, q[2], k)); k += 1
    elif o == 'CX':
        seq.append(('CX', n + 1, q[0], q[1]))
    else:
        seq.append((o, n + 1, tuple(q)))
# net CX effect between consecutive ANDs: compute the GF(2) linear map on wires between ANDs
import numpy as np
def net(cxs):
    M = {}
    for _, _, a, t in cxs:
        M.setdefault(t, set())
        # t ^= a : track as matrix rows: row[t] ^= row[a]
    return None
# simpler: print AND targets and the CX "sandwich-free" moves: CX a t where the same CX does not reappear before next AND
i = 0
out = []
ands = [s for s in seq if s[0] == 'AND']
print('ANDs', len(ands))
blocks = []
cur = []
for s in seq:
    if s[0] == 'AND':
        blocks.append((cur, s)); cur = []
    else:
        cur.append(s)
blocks.append((cur, None))
# For each gap between ANDs, compute CXs that are not cancelled (count parity of each (a,t) pair) -- approximate
for gap, a in blocks:
    from collections import Counter
    cnt = Counter((s[2], s[3]) for s in gap if s[0] == 'CX')
    odd = sorted(p for p, v in cnt.items() if v % 2)
    oth = [s for s in gap if s[0] not in ('CX',)]
    if a:
        out.append(f'AND#{a[3]} line {a[1]} -> q{a[2]}' + (f'   net-CX {odd}' if odd else '') + (f' other {oth}' if oth else ''))
    else:
        out.append(f'END net-CX {odd} other {oth}')
print('\n'.join(out))
