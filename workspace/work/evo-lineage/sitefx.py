import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from bitsim import Sim, parse
lines = open(sys.argv[1]).read().splitlines(); ins = parse(lines)
a, b = int(sys.argv[2]), int(sys.argv[3])   # 1-based inclusive line range
sim = Sim(62, B=3, seed=1)
for n in range(a - 1):
    sim.step(ins[n])
before = [v.copy() for v in sim.q]
for n in range(a - 1, b):
    sim.step(ins[n])
for j in range(62):
    if not np.array_equal(before[j], sim.q[j]):
        print('changed q%d' % j, 'nonzero before', before[j].any(), 'after', sim.q[j].any())
