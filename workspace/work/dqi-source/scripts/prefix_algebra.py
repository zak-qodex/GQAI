"""dqi-source: structure of the heads-1..P L contribution of the forward chain (moved before the chain).
Delta_g(u, heads) = sum_{k=1..P} T_k / (q_0 ... q_{k-1}); tests affinity in u^2 and B_g = Delta(0)."""
import random, sys
from chain_model import *
P = int(sys.argv[1]) if len(sys.argv) > 1 else 4
rng = random.Random(5)
def delta(u, heads, gi):
    ps, ct = params(gi); terms = []
    chain(u, 0, heads, gi, terms)
    tot = 0; scale = 1
    for k in range(1, P + 1):
        scale = fm(scale, ps[k - 1][0])
        tot ^= escale(terms[k - 1], finv(scale))
    return tot
for gi in (4, 8, 16):
    aff = 0; zeroB = 0; n = 200
    for _ in range(n):
        heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(2 * gi)]
        u1, u2 = rng.getrandbits(24), rng.getrandbits(24)
        d0 = delta(0, heads, gi)
        aff += (delta(u1, heads, gi) ^ delta(u2, heads, gi) ^ delta(u1 ^ u2, heads, gi) ^ d0) == 0
        zeroB += d0 == 0
    print(f'group {gi}: additive-in-u {aff}/{n}, B==0 {zeroB}/{n}')
# dependence of B on which heads (only heads 0..P matter?) and on the a/h parts
gi = 8
heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(2 * gi)]
base = delta(0, heads, gi)
for i in range(P + 1):
    for part in (0, 1):
        h2 = list(heads); x = list(h2[i]); x[part] ^= rng.getrandbits(12) | 1; h2[i] = tuple(x)
        print(f'head {i} part {"ah"[part]} changes B: {delta(0, h2, gi) != base}')
print('--- frame D1 = u + Hhat0: B1 = Delta at D1 = 0')
for gi in (4, 8, 16):
    ps, ct = params(gi); z = 0; n = 200; samp = []
    for _ in range(n):
        heads = [(rng.getrandbits(12), rng.getrandbits(12)) for _ in range(2 * gi)]
        u0 = hhat(heads[0][0], heads[0][1], ct)
        b1 = delta(u0, heads, gi); z += b1 == 0; samp.append(b1)
    print(f'group {gi}: B1==0 {z}/{n}')
