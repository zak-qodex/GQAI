"""dqi-source: nonlinear content of S_A = m1 G1 + m0 W + H1 R (P=4 prefix) on random head words: rank of its
coordinate functions modulo affine functions of the head bits, and of candidate decompositions."""
import random
import numpy as np
from chain_model import fm, ref
def sqrt12(x):
    for _ in range(11): x = fm(x, x)
    return x
kap0, kap1 = ref.groups[0]['kap'], ref.groups[1]['kap']
def pm(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] ^= fm(a, b)
    return r
def pa(*ps):
    n = max(len(p) for p in ps); o = [0] * n
    for p in ps:
        for i, c in enumerate(p): o[i] ^= c
    return o
m0, m1 = [kap0, 1, 1], [kap1, 1, 1]
rng = random.Random(2); S = 2000
rows = {k: [] for k in ('heads', 'SA', 'N', 'U', 'V', 'H1Y', 'sH3', 'sigH1')}
for _ in range(S):
    a1, h1, a2, h2, a3, h3, h4 = [rng.getrandbits(12) for _ in range(7)]
    s2, s4 = sqrt12(h2), sqrt12(h4); sig = s2 ^ s4
    H1, H2, H3 = [a1, h1], [a2, h2], [a3, h3]
    G1 = [sqrt12(a1 ^ fm(kap0, h1)), sqrt12(h1)]; G3 = [sqrt12(a3 ^ fm(kap1, h3)), sqrt12(h3)]
    W = pa(G3, [fm(s4, a3), fm(s4, h3)]); R = pa(pm(m1, [sig]), pm(H2, W))
    SA = pa(pm(m1, G1), pm(m0, W), pm(H1, R))
    N = pa(pm(m0, [fm(s4, a3), fm(s4, h3)]), pm(H1, R))
    vec = lambda p, n: [(c >> j) & 1 for c in (p + [0] * n)[:n] for j in range(12)]
    rows['heads'].append(vec([a1, h1, a2, h2, a3, h3, h4], 7)); rows['SA'].append(vec(SA, 4)); rows['N'].append(vec(N, 4))
    rows['H1Y'].append(vec(pm(H1, pm(H2, W)), 4)); rows['sH3'].append(vec(pm(m0, [fm(s4, a3), fm(s4, h3)]), 4))
    rows['sigH1'].append(vec(pm(m1, pm([sig], H1)), 4))
def f2rank(M):
    M = M.copy() % 2; r = 0
    for c in range(M.shape[1]):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]; nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] ^= M[r]; r += 1
        if r == M.shape[0]: break
    return r
Hm = np.vstack([np.array(rows['heads'], dtype=np.uint8).T, np.ones((1, S), dtype=np.uint8)])
rh = f2rank(Hm)
for k in ('SA', 'N', 'H1Y', 'sH3', 'sigH1'):
    X = np.array(rows[k], dtype=np.uint8).T
    print(k, 'nonlinear dimension (rank mod affine head functions):', f2rank(np.vstack([Hm, X])) - rh)
