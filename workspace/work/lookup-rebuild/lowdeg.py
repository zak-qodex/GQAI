"""Structure probes of the target space V (outputs at B, mod affine) on the 448 care points.

dim(V+aff  intersect  W) for W = restrictions of degree<=r polynomials, and functions of subsets of inputs.
"""
import sys
import os
import itertools
sys.path.insert(0, os.path.dirname(__file__))
from slp import *  # noqa

tabs, CM, care = load_table()
pts = [m for m in range(512) if care[m]]


def restrict(v):
    return sum(((v >> m) & 1) << i for i, m in enumerate(pts))


def mono(S):
    return sum(1 << m for m in range(512) if all((m >> k) & 1 for k in S))


aff = [restrict(xvar(k)) for k in range(9)] + [restrict(CM)]
V = [restrict(tabs[j]) for j in WORK]


def span_dim(vs):
    b = Basis()
    for v in vs:
        b.add(v)
    return b.dim()


def inter_dim(U, W):
    return span_dim(U) + span_dim(W) - span_dim(U + W)


VA = V + aff
print('dim V+aff', span_dim(VA))
for r in range(2, 9):
    W = [restrict(mono(S)) for d in range(r + 1) for S in itertools.combinations(range(9), d)]
    print('deg<=%d: dim W %d, dim (V+aff) cap W %d' % (r, span_dim(W), inter_dim(VA, W)))
# functions of input subsets
names = ['q14', 'q15', 'q16', 'q17', 'q18', 'q19', 'q20', 'q21', 'q23']
for size in (5, 6, 7, 8):
    best = []
    for S in itertools.combinations(range(9), size):
        W = [restrict(mono(T)) for d in range(size + 1) for T in itertools.combinations(S, d)]
        best.append((inter_dim(VA, W) - (size + 1), S))
    best.sort(reverse=True)
    print('subset size', size, 'top nonaffine dims:', [(b, [names[k] for k in S]) for b, S in best[:4]])
# per-segment structure: restrict to each of the 7 values of (q20,q21,q23); rank of V there
for hv in range(8):
    sel = [i for i, m in enumerate(pts) if (m >> 6) == hv]
    if not sel:
        continue
    def r2(v):
        return sum(((v >> i) & 1) << n for n, i in enumerate(sel))
    print('segment', format(hv, '03b'), 'points', len(sel), 'rank V there', span_dim([r2(v) for v in V]), 'rank V+aff', span_dim([r2(v) for v in VA]))
