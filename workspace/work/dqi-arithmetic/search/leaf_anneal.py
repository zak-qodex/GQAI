"""Annealing search for k ANDs l_i(x) m_i(x) whose alternating parts, together with the cached
symmetric A-C forms, span the alternating parts of the targets (T*A, T*C in GF(q)).
Objective = number of target dimensions not covered.  usage: leaf_anneal.py q k seconds seed"""
import random, sys, time, math
sys.path.insert(0, '.')
from tensors import gf_mul

q, K, secs, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
k, mod = {4: (2, 0x7), 8: (3, 0xB), 16: (4, 0x13)}[q]
n = 3 * k
pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
pidx = {p: t for t, p in enumerate(pairs)}
def alt(l, m):
    v = 0
    for (i, j), t in pidx.items():
        if ((l >> i) & (m >> j) & 1) ^ ((l >> j) & (m >> i) & 1):
            v |= 1 << t
    return v
Tsh, Ash, Csh = 0, k, 2 * k
# cached: all symmetric bilinear A-C forms: A^T S C, S symmetric -> basis e_ii, e_ij + e_ji
cached = []
for i in range(k):
    cached.append(alt(1 << (Ash + i), 1 << (Csh + i)))
    for j in range(i + 1, k):
        cached.append(alt(1 << (Ash + i), 1 << (Csh + j)) ^ alt(1 << (Ash + j), 1 << (Csh + i)))
targets = []
for bit in range(2 * k):
    v = 0
    for i in range(k):
        for j in range(k):
            src = Ash if bit < k else Csh
            if (gf_mul(1 << i, 1 << j, mod) >> (bit % k)) & 1:
                v ^= alt(1 << (Tsh + i), 1 << (src + j))
    targets.append(v)

def rank(vecs):
    basis = {}
    r = 0
    for v in vecs:
        while v:
            p = v.bit_length() - 1
            if p in basis: v ^= basis[p]
            else: basis[p] = v; r += 1; break
    return r
base_r = None
def deficiency(P):
    av = [alt(l, m) for l, m in P] + cached
    return rank(av + targets) - rank(av)

rng = random.Random(seed)
full = (1 << n) - 1
def rnd(): return rng.randrange(1, full + 1)
P = [(rnd(), rnd()) for _ in range(K)]
cur = deficiency(P); best = cur; t0 = time.time(); temp = 1.0; it = 0
while time.time() - t0 < secs:
    it += 1
    i = rng.randrange(K)
    old = P[i]
    r = rng.random()
    l, m = old
    if r < 0.4: l ^= 1 << rng.randrange(n)
    elif r < 0.8: m ^= 1 << rng.randrange(n)
    else: l, m = rnd(), rnd()
    if not l or not m or l == m: continue
    P[i] = (l, m)
    d = deficiency(P)
    if d <= cur or rng.random() < math.exp((cur - d) / max(temp, 1e-3)):
        cur = d
        if d < best:
            best = d
            print(f'q={q} K={K} seed {seed} deficiency {d} it {it}', flush=True)
        if d == 0:
            print('FOUND', P, flush=True); break
    else:
        P[i] = old
    temp = max(0.05, 1.0 - (time.time() - t0) / secs)
    if it % 20000 == 0 and cur > 0:
        temp = 0.6
print('END best', best)
