"""Describe a region [A,B): live wires at A, wires changed, gate counts, and for each output wire
the minimal set of input wires (at A) it depends on (by truth-table functional dependence test)."""
import os, sys, numpy as np, itertools
sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse, N
lines = open(sys.argv[1]).read().splitlines(); ins = parse(lines)
A, B = int(sys.argv[2]), int(sys.argv[3])
cand_in = [int(v) for v in sys.argv[4].split(',')] if len(sys.argv) > 4 else None
sim = Sim(62, B=1, seed=2)
for n in range(A): sim.step(ins[n])
SA = [v.copy() for v in sim.q]
for n in range(A, B): sim.step(ins[n])
SB = [v.copy() for v in sim.q]
def bits(v):
    return np.unpackbits(v[0].view(np.uint8), bitorder='little')[:N].astype(np.uint32)
liveA = [j for j in range(62) if SA[j].any()]
chg = [j for j in range(62) if not np.array_equal(SA[j], SB[j])]
print('live at A', liveA); print('changed', chg)
from collections import Counter
print(Counter(ins[n][0] for n in range(A, B)))
if cand_in:
    key = np.zeros(N, np.uint64)
    for k, j in enumerate(cand_in):
        key |= bits(SA[j]).astype(np.uint64) << np.uint64(k)
    nkeys = len(np.unique(key)); print('distinct input tuples', nkeys)
    for j in chg:
        o = bits(SB[j])
        # functional dependence: each key maps to one output value
        tab = {}
        k1 = np.unique(key[o == 1]); k0 = np.unique(key[o == 0])
        ok = len(np.intersect1d(k0, k1)) == 0
        print('q%d' % j, 'function of inputs' if ok else 'NOT a function', 'ones', int(o.sum()))
