"""dqi-source: explicit F-coefficients of PA = Den*A (deg 6) and PB = Den*B (deg 8), Den = q0q1q2q3, for heads 1..4,
solved from groups 6..16; tests divisibility by fixed polynomials (m0, m1, m2, z, z+1)."""
import random, sys
import numpy as np
from chain_model import *
from prefix_poly import delta, gam, epow, G
rng = random.Random(21)
def solve(vals, d):
    rows, rhs = [], []
    for g, v in zip(G, vals):
        gp = [epow(gam(g), i) for i in range(d + 1)]
        for bit in range(24):
            rows.append([(escale(gp[i], 1 << j) >> bit) & 1 for i in range(d + 1) for j in range(12)]); rhs.append((v >> bit) & 1)
    M = np.hstack([np.array(rows, dtype=np.uint8), np.array(rhs, dtype=np.uint8)[:, None]]); n = (d + 1) * 12; r = 0; piv = []
    for c in range(n):
        p = np.nonzero(M[r:, c])[0]
        if len(p) == 0: continue
        p = r + p[0]; M[[r, p]] = M[[p, r]]; nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] ^= M[r]; piv.append(c); r += 1
    assert r == n, f'not unique: rank {r} of {n}'
    x = [0] * n
    for i, c in enumerate(piv): x[c] = int(M[i, -1])
    return [sum(x[i * 12 + j] << j for j in range(12)) for i in range(d + 1)]
def pdivmod(a, b):
    a = list(a); q = [0] * max(1, len(a) - len(b) + 1); ib = finv(b[-1])
    for i in range(len(a) - len(b), -1, -1):
        c = fm(a[i + len(b) - 1], ib); q[i] = c
        for j, bj in enumerate(b): a[i + j] ^= fm(c, bj)
    return q, a[:len(b) - 1]
def mpoly(j): return [ref.groups[j]['kap'], 1, 1]
heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(32)]
dq = lambda g: fm(fm(params(g)[0][0][0], params(g)[0][1][0]), fm(params(g)[0][2][0], params(g)[0][3][0]))
A = []; B = []
for g in G:
    b = delta(0, heads, g); a = delta(1, heads, g) ^ b; A.append(escale(a, dq(g))); B.append(escale(b, dq(g)))
PA = solve(A, 6); PB = solve(B, 8)
print('PA', PA); print('PB', PB)
for name, poly in (('PA', PA), ('PB', PB)):
    for dn, dv in (('m0', mpoly(0)), ('m1', mpoly(1)), ('m2', mpoly(2)), ('z', [0, 1]), ('z+1', [1, 1]), ('m0^2', [fm(ref.groups[0]['kap'], ref.groups[0]['kap']), 0, 1]), ('m1^2', [fm(ref.groups[1]['kap'], ref.groups[1]['kap']), 0, 1])):
        q, r = pdivmod(poly, dv); print(f'{name} divisible by {dn}: {not any(r)}')
