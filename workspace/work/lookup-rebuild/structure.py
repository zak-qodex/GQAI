"""Structure of the original lookup: per-wire AND counts, completion order, span growth."""
import sys
import os
sys.path.insert(0, os.path.dirname(__file__))
from slp import *  # noqa

lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
tabs, CM, care = load_table()
ands, q = run_slp(lines)
for j in WORK:
    assert q[j] & CM == tabs[j]
aff = [xvar(k) & CM for k in range(9)] + [CM]
Bs = Basis()
for v in aff:
    Bs.add(v)
Vb = Basis()
for v in aff:
    Vb.add(v)
for j in WORK:
    Vb.add(tabs[j])
print('dim affine', Bs.dim(), 'dim affine+outputs', Vb.dim())
from collections import Counter
print('ANDs per target:', sorted(Counter(a['t'] for a in ands).items()))
last = {}
for i, a in enumerate(ands):
    last[a['t']] = i
# span of wire contents (mod affine) after each AND, and how much of V it contains
cnt = 0
for i, a in enumerate(ands):
    if i % 10 == 9 or i == len(ands) - 1:
        S = Basis()
        for v in aff:
            S.add(v)
        nz = 0
        for j in WORK:
            w = (a['wires'][j] ^ (a['a'] & a['b'] if j == a['t'] else 0)) & CM
            if w:
                nz += 1
            S.add(w)
        # dim of V intersect S = dim V + dim S - dim(V+S)
        U = Basis()
        for r in list(S.rows.values()):
            U.add(r[0])
        for j in WORK:
            U.add(tabs[j])
        inter = (Vb.dim()) + S.dim() - U.dim()
        print(f'after AND {i+1}: live work wires {nz}, dim S {S.dim()-10}, dim(V cap S) {inter-10}')
# operand complexity: how many work wires feed each operand
