"""dqi-source: F2-rank of the coordinate functions of A_g and B_g (heads-1..P prefix L-terms, Delta = u^2 A_g + B_g)
over groups G, evaluated on random heads. Small rank => a small shared state suffices (per group: linear maps).
Also tests which feature sets (head bits + products) span them. Usage: prefix_rank.py P GLO GHI [S]"""
import random, sys
import numpy as np
from chain_model import *
P, GLO, GHI = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); S = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
rng = random.Random(7)
def delta(u, heads, gi):
    ps, ct = params(gi); terms = []
    chain(u, 0, heads, gi, terms)
    tot = 0; scale = 1
    for k in range(1, P + 1):
        scale = fm(scale, ps[k - 1][0]); tot ^= escale(terms[k - 1], finv(scale))
    return tot
def esqrt(x):  # inverse Frobenius on E (2^24 field): x^(2^23)
    for _ in range(23): x = esq(x)
    return x
def f2rank(M):
    M = M.copy() % 2; M = M.astype(np.uint8); r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = np.nonzero(M[r:, c])[0]
        if len(piv) == 0: continue
        p = r + piv[0]; M[[r, p]] = M[[p, r]]
        nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]
        M[nz] ^= M[r]; r += 1
        if r == rows: break
    return r
groups = list(range(GLO, GHI + 1))
Arows, Brows, Hrows = [], [], []
for _ in range(S):
    heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(2 * max(groups))]
    av, bv = [], []
    for gi in groups:
        B = delta(0, heads, gi); A = delta(1, heads, gi) ^ B   # u=1 -> u^2=1
        av.append(A); bv.append(B)
    Arows.append([(x >> j) & 1 for x in av for j in range(24)])
    Brows.append([(x >> j) & 1 for x in bv for j in range(24)])
    Hrows.append([(heads[i][p] >> j) & 1 for i in range(P + 1) for p in (0, 1) for j in range(12)])
A = np.array(Arows, dtype=np.uint8).T; B = np.array(Brows, dtype=np.uint8).T; H = np.array(Hrows, dtype=np.uint8).T
one = np.ones((1, S), dtype=np.uint8)
print('groups', groups[0], '..', groups[-1], 'P', P, 'samples', S)
print('rank A coords', f2rank(A), 'of', A.shape[0], '| rank B', f2rank(B), '| rank A+B', f2rank(np.vstack([A, B])))
print('head bits rank', f2rank(H), '| A within span(heads,1)?', f2rank(np.vstack([A, H, one])) == f2rank(np.vstack([H, one])))
# degree tests: features = F-products of pairs (and triples) of the 12-bit head words
words_vals = []
rng2 = random.Random(11)
W = 2 * (P + 1)
def feats(ws, deg):
    out = []
    import itertools
    for d in range(2, deg + 1):
        for combo in itertools.combinations(range(W), d):
            v = 1
            for i in combo: v = fm(v, ws[i])
            out.append(v)
    return out
for deg in ():
    S2 = 900 if deg == 2 else 3200
    Ar, Br, Fr = [], [], []
    for _ in range(S2):
        heads = [(rng2.getrandbits(12), rng2.getrandbits(12)) for _ in range(2 * max(groups))]
        ws = [heads[i][p] for i in range(P + 1) for p in (0, 1)]
        fv = feats(ws, deg)
        Fr.append([(x >> j) & 1 for x in ws + fv for j in range(12)] + [1])
        av, bv = [], []
        for gi in groups:
            B_ = delta(0, heads, gi); av.append(delta(1, heads, gi) ^ B_); bv.append(B_)
        Ar.append([(x >> j) & 1 for x in av for j in range(24)]); Br.append([(x >> j) & 1 for x in bv for j in range(24)])
    Fm = np.array(Fr, dtype=np.uint8).T; Am = np.array(Ar, dtype=np.uint8).T; Bm = np.array(Br, dtype=np.uint8).T
    rf = f2rank(Fm)
    print(f'deg<={deg}: feature rank {rf} ({Fm.shape[0]} rows, {S2} samples); A in span {f2rank(np.vstack([Fm, Am])) == rf}; B in span {f2rank(np.vstack([Fm, Bm])) == rf}')
