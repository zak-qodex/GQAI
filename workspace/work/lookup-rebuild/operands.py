"""Operand structure of the original lookup ANDs: express each operand over inputs + current wires."""
import sys
import os
sys.path.insert(0, os.path.dirname(__file__))
from slp import *  # noqa

lines = open('work/evo-lineage/cand/a9.kmx').read().splitlines()
tabs, CM, care = load_table()
ands, q = run_slp(lines)
names = ['x%d' % k for k in range(9)] + ['1']
for i, a in enumerate(ands):
    Bs = Basis()
    labs = []
    for k in range(9):
        Bs.add(xvar(k) & CM); labs.append('x%d' % k)
    Bs.add(CM); labs.append('1')
    for j in WORK:
        if j == a['t']:
            continue
        w = a['wires'][j] & CM
        if w and Bs.add(w):
            labs.append('w%d' % j)
        elif w:
            Bs.nl  # dependent wire
    def expr(v):
        r, lab = Bs.reduce(v & CM)
        assert r == 0
        return [labs[b] for b in range(len(labs)) if (lab >> b) & 1]
    ea, eb = expr(a['a']), expr(a['b'])
    tgt_before = a['wires'][a['t']] & CM
    print(i, 'line', a['n'], 't', a['t'], 'tgt0' if tgt_before == 0 else 'tgt+', '| A:', ' '.join(ea), '| B:', ' '.join(eb))
