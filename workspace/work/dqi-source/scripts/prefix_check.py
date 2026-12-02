"""dqi-source: check closed forms for the moved prefix L-terms against the chain model.
P=2: v = a*D1 + s2, a = (G1 + s2*H1)(gamma)/m0(gamma).
P=4: v = a*D1 + sigma + Y(gamma)/m1(gamma), a = S_A(gamma)/(m0 m1)(gamma),
     S_A = m1 G1 + m1 H1 sigma + m0 W + H1 Y, W = G3 + s4 H3, Y = H2 W, sigma = s2 + s4."""
import random
from chain_model import *
rng = random.Random(4)
def sq(x): return fm(x, x)
def sqrt12(x):
    for _ in range(11): x = fm(x, x)
    return x
def ev(poly, g):  # F-poly coefficients -> E value at gamma_g
    c = ref.groups[g]['c']; gam = c | 4096; r = 0; p = 1
    for co in poly: r ^= escale(p, co); p = emul(p, gam)
    return r
def padd(*ps):
    n = max(len(p) for p in ps); return [__import__('functools').reduce(lambda a, b: a ^ b, [p[i] if i < len(p) else 0 for p in ps]) for i in range(n)]
def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] ^= fm(a, b)
    return r
def delta(u, heads, gi, P):
    ps, ct = params(gi); terms = []
    chain(u, 0, heads, gi, terms); tot = 0; scale = 1
    for k in range(1, P + 1):
        scale = fm(scale, ps[k - 1][0]); tot ^= escale(terms[k - 1], finv(scale))
    return tot
kap = lambda j: ref.groups[j]['kap']
bad2 = bad4 = 0
for t in range(300):
    gi = rng.choice(range(6, 17))
    heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(2 * gi)]
    u = rng.getrandbits(24); ps, ct = params(gi)
    (a0, h0), (a1, h1), (a2, h2), (a3, h3), (a4, h4) = heads[:5]
    D1 = u ^ hhat(a0, h0, ct)
    H1 = [a1, h1]; H2 = [a2, h2]; H3 = [a3, h3]
    G1 = [sqrt12(a1 ^ fm(kap(0), h1)), sqrt12(h1)]; G3 = [sqrt12(a3 ^ fm(kap(1), h3)), sqrt12(h3)]
    s2, s4 = sqrt12(h2), sqrt12(h4); sig = s2 ^ s4
    m0 = [kap(0), 1, 1]; m1 = [kap(1), 1, 1]
    # P=2
    a = escale(ev(padd(G1, [fm(s2, a1), fm(s2, h1)]), gi), finv(ps[0][0]))
    v = emul(a, D1) ^ s2
    bad2 += esq(v) != delta(u, heads, gi, 2)
    # P=4
    W = padd(G3, [fm(s4, a3), fm(s4, h3)]); Y = pmul(H2, W)
    SA = padd(pmul(m1, G1), pmul(m1, [fm(sig, a1), fm(sig, h1)]), pmul(m0, W), pmul(H1, Y))
    m0m1 = fm(ps[0][0], ps[2][0])
    a4 = escale(ev(SA, gi), finv(m0m1))
    v4 = emul(a4, D1) ^ sig ^ escale(ev(Y, gi), finv(ps[2][0]))
    bad4 += esq(v4) != delta(u, heads, gi, 4)
print('P=2 mismatches', bad2, '/300;  P=4 mismatches', bad4, '/300')
