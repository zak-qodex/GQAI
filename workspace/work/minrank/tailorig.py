"""Check the closure model on the original 7 helpers (q15..q20, q24 at line 45691, forced-1 branch)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailcore import *  # noqa
tab, S = load()
Sv = [tab[w] for w in S]
V = [tab[w] for w in OUTS]
d = np.load('work/minrank/tail_45691_b1.npz')
t2 = {int(w): int(''.join(map(str, d['T'][i][::-1])), 2) for i, w in enumerate(d['wires'])}
for w in S:
    assert t2[w] == tab[w], w
H = [15, 16, 17, 18, 19, 24, 20]
hs = [t2[h] for h in H]
QS = quad_S(Sv)
for k in range(len(H) + 1):
    R, steps = closure(Sv, hs[:k], V, QS)
    print('helpers', H[:k], 'erasable dim', len(R), 'Q dims', steps)
# each helper: product of two forms over span(1,S,earlier)?  degree of each helper in x
def anf_deg(f):
    a = [(f >> i) & 1 for i in range(256)]
    for k in range(8):
        for i in range(256):
            if (i >> k) & 1:
                a[i] ^= a[i ^ (1 << k)]
    return max((bin(i).count('1') for i in range(256) if a[i]), default=-1)
print('helper degrees', [anf_deg(h) for h in hs])
print('output degrees', [anf_deg(v) for v in V])
print('S degrees', [anf_deg(v) for v in Sv])
