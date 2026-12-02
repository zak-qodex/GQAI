"""dqi-source: fit w_g * X_g = sum_{i<=m} c_g^i Phi_i (Phi_i in E shared, c_g = groups[g]['c'] in F) for X in {A, B}
for fixed random heads, over groups 6..16, for several normalizers w_g. Prints the smallest m that fits."""
import random, sys
from chain_model import *
P = int(sys.argv[1]) if len(sys.argv) > 1 else 4
rng = random.Random(3)
G = list(range(int(sys.argv[2]) if len(sys.argv) > 2 else 6, 17))
def delta(u, heads, gi):
    ps, ct = params(gi); terms = []
    chain(u, 0, heads, gi, terms)
    tot = 0; scale = 1
    for k in range(1, P + 1):
        scale = fm(scale, ps[k - 1][0]); tot ^= escale(terms[k - 1], finv(scale))
    return tot
def prodq(gi, n):
    ps, _ = params(gi); s = 1
    for k in range(n): s = fm(s, ps[k][0])
    return s
def solve_fit(cs, ys, m):
    """Interpolate degree-m polynomial (F coefficients act on E values) through first m+1 points, check rest."""
    pts = list(zip(cs, ys))
    base = pts[:m + 1]
    def lag(x):
        tot = 0
        for i, (ci, yi) in enumerate(base):
            num, den = 1, 1
            for j, (cj, _) in enumerate(base):
                if j != i: num = fm(num, x ^ cj); den = fm(den, ci ^ cj)
            tot ^= escale(yi, fm(num, finv(den)))
        return tot
    return all(lag(c) == y for c, y in pts[m + 1:])
heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(32)]
cs = [ref.groups[g]['c'] for g in G]
for name in ('A', 'B'):
    X = []
    for g in G:
        B_ = delta(0, heads, g); X.append(delta(1, heads, g) ^ B_ if name == 'A' else B_)
    for wname, wf in [('1', lambda g: 1)] + [(f'prodq{n}', (lambda n: lambda g: prodq(g, n))(n)) for n in range(1, P + 2)]:
        ys = [escale(x, wf(g)) for x, g in zip(X, G)]
        best = next((m for m in range(len(G) - 1) if solve_fit(cs, ys, m)), None)
        print(f'{name}: normalizer {wname:7s} -> poly degree in c_g: {best}')
