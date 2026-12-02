"""Extract the lookup region's truth tables: inputs q14..q21,q23 at line 261; outputs at 14106."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from bitsim import Sim, parse, N
lines = open(sys.argv[1]).read().splitlines(); ins = parse(lines)
A, B = 261, 14106
INP = [14, 15, 16, 17, 18, 19, 20, 21, 23]
sim = Sim(62, B=1, seed=2)
for n in range(A): sim.step(ins[n])
def bits(v): return np.unpackbits(v[0].view(np.uint8), bitorder='little')[:N].astype(np.int64)
key = np.zeros(N, np.int64)
for k, j in enumerate(INP): key |= bits(sim.q[j]) << k
for n in range(A, B): sim.step(ins[n])
OUT = [j for j in range(62) if j not in range(0, 22) and j != 23]
care = np.zeros(512, bool); care[np.unique(key)] = True
T = np.full((len(OUT), 512), -1, np.int8)
for a, j in enumerate(OUT):
    o = bits(sim.q[j]); u, idx = np.unique(key, return_index=True); T[a, u] = o[idx]
np.savez('work/evo-lineage/lut/table.npz', T=T, care=care, OUT=np.array(OUT), INP=np.array(INP))
print('care points', care.sum(), 'outputs', len(OUT))
# per-input-bit: constant on care set?
for k in range(9):
    v = (np.arange(512) >> k) & 1
    print('inp', INP[k], 'values on care', set(v[care]))
