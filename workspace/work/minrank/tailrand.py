"""Random helper sets: how much of the 10-dim tail space does the closure erase?"""
import random
import sys
import time
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailcore import *  # noqa

tab, S = load()
Sv = [tab[w] for w in S]
V = [tab[w] for w in OUTS]
QS = quad_S(Sv)
rng = random.Random(1)
for m in [3, 4, 5, 6, 7]:
    t0 = time.time()
    hist = {}
    for trial in range(int(sys.argv[1]) if len(sys.argv) > 1 else 40):
        spec = []
        for i in range(m):
            n = 20 + i
            spec.append((rng.getrandbits(n), rng.getrandbits(n)))
        hs = build_helpers(Sv, spec)
        R, steps = closure(Sv, hs, V, QS)
        hist[len(R)] = hist.get(len(R), 0) + 1
    print('m', m, 'erasable-dim histogram', sorted(hist.items()), 'steps(last)', steps, f'{time.time()-t0:.1f}s', flush=True)
