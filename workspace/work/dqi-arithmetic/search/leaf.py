"""Leaf search: fewest ANDs for (T*A, T*C) in GF(q) given cached ANDs of the product A*C.

Variables (bit order): T = bits 0..k-1, A = k..2k-1, C = 2k..3k-1.  Cost model: a costed term is
l(x) m(x) (l, m linear forms over all 3k bits, any mixing), contributing its alternating part l^m
to an output vector c.  Cached terms are the ANDs (s.A)(s'.C) the norm already computed; their
outputs are free.  Linear leftovers are CNOTs.  Moves: flips between costed terms sharing a vector,
free flips against cached wedges, and merges.
usage: leaf.py q seconds seed
"""
import random, sys, time
sys.path.insert(0, '.')
from tensors import gf_mul
from quadflip import span3, wedge_tensor

q = int(sys.argv[1]); secs = float(sys.argv[2]); seed = int(sys.argv[3])
if q == 8:
    k, mod, cmasks = 3, 0xB, [1, 7, 4, 5, 6, 3]      # symmetric rank-6 GF(8) masks (field.py)
elif q == 4:
    k, mod, cmasks = 2, 0x7, [1, 2, 3]
elif q == 16:
    k, mod, cmasks = 4, 0x13, None
n = 3 * k
T = lambda m: m
A = lambda m: m << k
C = lambda m: m << (2 * k)
if cmasks is None:
    from flip import search
    from tensors import eval_terms, naive_terms
    TT = [[gf_mul(1 << i, 1 << j, mod) for j in range(k)] for i in range(k)]
    r = search(naive_terms(TT), lambda S: eval_terms(S, k, k) == TT, 9, 30, 1)
    cached = [(A(a), C(b)) for a, b, _ in r]
else:
    cached = [(A(m), C(m)) for m in cmasks]
# target: out bits 0..k-1 = T*A, k..2k-1 = T*C
target = {}
for i in range(k):
    for j in range(k):
        target[(i, k + j)] = target.get((i, k + j), 0) ^ gf_mul(1 << i, 1 << j, mod)
        target[(i, 2 * k + j)] = target.get((i, 2 * k + j), 0) ^ (gf_mul(1 << i, 1 << j, mod) << k)
target = {kk: v for kk, v in target.items() if v}
pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
pidx = {p: t for t, p in enumerate(pairs)}

def altvec(l, m):
    v = 0
    for (i, j), t in pidx.items():
        if ((l >> i & 1) & (m >> j & 1)) ^ ((l >> j & 1) & (m >> i & 1)):
            v |= 1 << t
    return v

cached_vecs = [altvec(l, m) for l, m in cached]
# reduce basis of cached span
def reduce_basis(vecs):
    basis = {}
    for v in vecs:
        while v:
            p = v.bit_length() - 1
            if p in basis: v ^= basis[p]
            else: basis[p] = v; break
    return basis
CB = reduce_basis(cached_vecs)
def in_cached(v):
    while v:
        p = v.bit_length() - 1
        if p in CB: v ^= CB[p]
        else: return False
    return True

def verify(S):
    W = wedge_tensor(S, n)
    keys = set(W) | set(target)
    # residual per output bit must lie in span(cached)
    for bit in range(2 * k):
        v = 0
        for key in keys:
            if ((W.get(key, 0) ^ target.get(key, 0)) >> bit) & 1:
                v |= 1 << pidx[key]
        if not in_cached(v): return False
    return True

cached_set = set()
for l, m in cached:
    cached_set.add(tuple(sorted(span3(l, m))))
cached_by_vec = {}
for l, m in cached:
    for v in span3(l, m):
        cached_by_vec.setdefault(v, []).append([w for w in span3(l, m) if w != v])

def clean(S):
    changed = True
    while changed:
        changed = False
        S = [t for t in S if t[0] and t[1] and t[0] != t[1] and t[2]]
        for i, (l, m, c) in enumerate(S):
            if tuple(sorted(span3(l, m))) in cached_set:
                S.pop(i); changed = True; break
        if changed: continue
        seen = {}
        for i, (l, m, c) in enumerate(S):
            key = tuple(sorted(span3(l, m)))
            if key in seen:
                j = seen[key]; S[j] = (S[j][0], S[j][1], S[j][2] ^ c); S.pop(i); changed = True; break
            seen[key] = i
        if changed: continue
        byc = {}
        for i, t in enumerate(S): byc.setdefault(t[2], []).append(i)
        for c, idx in byc.items():
            vec = {}
            for i in idx:
                for v in span3(*S[i][:2]):
                    if v in vec and vec[v] != i:
                        j = vec[v]
                        a = [w for w in span3(*S[i][:2]) if w != v][0]
                        b = [w for w in span3(*S[j][:2]) if w != v][0]
                        S[j] = (v, a ^ b, c); S.pop(i); changed = True; break
                    vec[v] = i
                if changed: break
            if changed: break
    return S

rng = random.Random(seed)
S0 = []
for i in range(k):
    for j in range(k):
        for side, sh in ((A, 0), (C, k)):
            v = gf_mul(1 << i, 1 << j, mod) << sh
            if v: S0.append((T(1 << i), side(1 << j), v))
S = clean(S0); assert verify(S)
best = list(S); t0 = time.time(); steps = 0; last = 0
while time.time() - t0 < secs:
    steps += 1
    r = rng.random()
    i = rng.randrange(len(S))
    l, m, c = S[i]
    if r < 0.3:
        # free flip with cached wedge sharing a vector
        v = rng.choice(span3(l, m))
        if v in cached_by_vec:
            m1 = rng.choice([w for w in span3(l, m) if w != v])
            m2 = rng.choice(rng.choice(cached_by_vec[v]))
            S[i] = (v, m1 ^ m2, c)
    else:
        v = rng.choice(span3(l, m))
        cands = [j for j in range(len(S)) if j != i and v in span3(*S[j][:2])]
        if cands:
            j = rng.choice(cands)
            m1 = rng.choice([w for w in span3(l, m) if w != v])
            m2 = rng.choice([w for w in span3(*S[j][:2]) if w != v])
            c2 = S[j][2]
            S[i] = (v, m1 ^ m2, c); S[j] = (v, m2, c ^ c2)
    S = clean(S)
    if len(S) < len(best):
        if verify(S):
            best = list(S); last = steps
            print(f'q={q} seed {seed} costed {len(S)} step {steps}', flush=True)
        else:
            print('verify fail'); S = list(best)
    if steps - last > 200000:
        a, bb = rng.sample(range(len(best)), 2)
        S = list(best); l, m, c = S[a]; l2 = S[bb][0]
        S[a] = (l ^ l2, m, c); S.append((l2, m, c)); last = steps
print('FINAL', len(best), best)
