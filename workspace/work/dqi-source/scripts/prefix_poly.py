"""dqi-source: find normalizer w_g with w_g*X_g = sum_{i<=d} p_i gamma_g^i (p_i in F) for X in {A,B}, groups 6..16.
gamma_g = c_g + w in E (w = 1<<12). Usage: prefix_poly.py P"""
import sys, random
import numpy as np
from chain_model import *
P = int(sys.argv[1]) if len(sys.argv) > 1 else 4
rng = random.Random(9)
def delta(u, heads, gi):
    ps, ct = params(gi); terms = []
    chain(u, 0, heads, gi, terms)
    tot = 0; scale = 1
    for k in range(1, P + 1):
        scale = fm(scale, ps[k - 1][0]); tot ^= escale(terms[k - 1], finv(scale))
    return tot
def gam(g): return ref.groups[g]['c'] | 4096
def epow(x, n):
    r = 1
    for _ in range(n): r = emul(r, x)
    return r
def m_of(j, g): return ref.groups[j]['kap'] ^ ref.groups[g]['kap']
G = list(range(6, 17))
def fit(vals, d):
    """Solve sum p_i gamma^i = vals over F2 bit-level (p_i 12-bit), via linear algebra on bits; check consistency."""
    # unknown bits: (d+1)*12 ; equations: 24 per group
    rows, rhs = [], []
    for g, v in zip(G, vals):
        gp = [epow(gam(g), i) for i in range(d + 1)]
        for bit in range(24):
            row = []
            for i in range(d + 1):
                for j in range(12):
                    row.append((escale(gp[i], 1 << j) >> bit) & 1)
            rows.append(row); rhs.append((v >> bit) & 1)
    M = np.array(rows, dtype=np.uint8); y = np.array(rhs, dtype=np.uint8)
    Aug = np.hstack([M, y[:, None]]); r = 0
    for c in range(M.shape[1]):
        piv = np.nonzero(Aug[r:, c])[0]
        if len(piv) == 0: continue
        p = r + piv[0]; Aug[[r, p]] = Aug[[p, r]]; nz = np.nonzero(Aug[:, c])[0]; nz = nz[nz != r]; Aug[nz] ^= Aug[r]; r += 1
    return not any(Aug[r:, -1])
norms = {'1': lambda g: 1}
for n in range(1, P + 2): norms[f'q<{n}'] = (lambda n: lambda g: (lambda ps: __import__('functools').reduce(fm, [p[0] for p in ps[:n]], 1))(params(g)[0]))(n)
norms['m0'] = lambda g: m_of(0, g); norms['m0m1'] = lambda g: fm(m_of(0, g), m_of(1, g))
norms['m0m1m2'] = lambda g: fm(fm(m_of(0, g), m_of(1, g)), m_of(2, g))
norms['m0^2m1'] = lambda g: fm(fm(m_of(0, g), m_of(0, g)), m_of(1, g))
norms['m0m1^2'] = lambda g: fm(fm(m_of(0, g), m_of(1, g)), m_of(1, g))
heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(32)]
A = []; B = []
for g in G:
    b = delta(0, heads, g); A.append(delta(1, heads, g) ^ b); B.append(b)
for name, wf in norms.items():
    res = []
    for lab, X in (('A', A), ('B', B)):
        ys = [escale(x, wf(g)) for x, g in zip(X, G)]
        d = next((d for d in range(0, 9) if fit(ys, d)), None); res.append(f'{lab} deg {d}')
    print(f'{name:8s}', *res)
