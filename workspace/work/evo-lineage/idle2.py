"""For idle wires in long peak clusters: is the wire value in span(wires + pairwise products of
selected wires)?  run.sh idle2.py IN.kmx LINE w1,w2,...  (LINE 0-based, before executing it)"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse
from analyze import sample_positions, samp
from merge import Basis
lines = open(sys.argv[1]).read().splitlines(); ins = parse(lines)
L = int(sys.argv[2]); targets = [int(v) for v in sys.argv[3].split(',')]
sim = Sim(62, B=3, seed=2)
for n in range(L):
    sim.step(ins[n])
pos = sample_positions(3, np.random.default_rng(41))
one = samp(sim.M, pos)
ws = [samp(sim.q[j], pos) for j in range(62)]
live = [j for j in range(62) if sim.q[j].any()]
for t in targets:
    others = [j for j in live if j != t]
    vecs = [(j, ws[j]) for j in others] + [('1', one)]
    for a_ in range(len(others)):
        for b_ in range(a_ + 1, len(others)):
            a, b = others[a_], others[b_]
            vecs.append(((a, b), ws[a] & ws[b]))
    B = Basis(vecs)
    s = B.solve(ws[t])
    print('q%d' % t, 'rank', len(B.rows), 'quadratic' if s is not None else 'no', (len([z for z in s if isinstance(z, tuple)]) if s else ''), flush=True)
