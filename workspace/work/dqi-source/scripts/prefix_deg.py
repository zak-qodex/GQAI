"""dqi-source: normalized prefix polynomials A'(c) = Den(c) A(c), B'(c) = Den(c) B(c) (Den = prod_{k<4} q_k(c)),
interpolated from groups 4..16 (13 points), evaluated at degenerate c (c_j, c_j+1 for nodes 0..2).
Reports which head words each value depends on and whether it is zero."""
import random
from chain_model import *
from prefix_fit import delta, prodq, rng
G = list(range(4, 17)); cs = [ref.groups[g]['c'] for g in G]
def interp(ys, x, m):
    base = list(zip(cs, ys))[:m + 1]; tot = 0
    for i, (ci, yi) in enumerate(base):
        num, den = 1, 1
        for j, (cj, _) in enumerate(base):
            if j != i: num = fm(num, x ^ cj); den = fm(den, ci ^ cj)
        tot ^= escale(yi, fm(num, finv(den)))
    return tot
def values(heads):
    A, B = [], []
    for g in G:
        b = delta(0, heads, g); a = delta(1, heads, g) ^ b; d = prodq(g, 4)
        A.append(escale(a, d)); B.append(escale(b, d))
    return A, B
pts = {f'c{j}': ref.groups[j]['c'] for j in range(3)}
pts.update({f'c{j}+1': ref.groups[j]['c'] ^ 1 for j in range(3)})
heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(32)]
A0, B0 = values(heads)
for name, x in pts.items():
    for lab, ys, m in (('A', A0, 6), ('B', B0, 8)):
        v = interp(ys, x, m); dep = []
        for i in range(5):
            for p in (0, 1):
                h2 = list(heads); t = list(h2[i]); t[p] ^= 0x5a3; h2[i] = tuple(t)
                A1, B1 = values(h2)
                if interp(A1 if lab == 'A' else B1, x, m) != v: dep.append(f'{"ah"[p]}{i}')
        print(f'{lab}\'({name}={x}) zero={v == 0} depends on {dep}')
