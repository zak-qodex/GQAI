"""Flip-graph search for quadratic (wedge) decompositions over GF(2).
Term (l,m,c): contributes the quadratic l(v)m(v) to output c; only the alternating part
l^m (wedge) matters, linear leftovers are fixed by CNOTs.  Target: alternating tensor A[(i,j)] = c."""
import random, time, sys
from collections import defaultdict

def wedge_tensor(terms, n):
    A = {}
    for l, m, c in terms:
        for i in range(n):
            li, mi = l >> i & 1, m >> i & 1
            if not (li or mi): continue
            for j in range(i+1, n):
                if (li & (m >> j & 1)) ^ (mi & (l >> j & 1)):
                    A[(i, j)] = A.get((i, j), 0) ^ c
    return {k: v for k, v in A.items() if v}

def canon(t):
    l, m, c = t
    return t

def span3(l, m): return (l, m, l ^ m)

def reduce(S):
    changed = True
    while changed:
        changed = False
        S = [t for t in S if t[2] and t[0] and t[1] and t[0] != t[1]]
        # same span -> merge outputs
        seen = {}
        for i, (l, m, c) in enumerate(S):
            key = tuple(sorted(span3(l, m)))
            if key in seen:
                j = seen[key]; l2, m2, c2 = S[j]
                S[j] = (l2, m2, c2 ^ c); S.pop(i); changed = True; break
            seen[key] = i
        if changed: continue
        # same output and shared vector -> merge
        byc = defaultdict(list)
        for i, t in enumerate(S): byc[t[2]].append(i)
        for c, idx in byc.items():
            if len(idx) < 2: continue
            vec = {}
            for i in idx:
                l, m, _ = S[i]
                for v in span3(l, m):
                    if v in vec and vec[v] != i:
                        j = vec[v]
                        a = [w for w in span3(*S[i][:2]) if w != v][0]
                        b = [w for w in span3(*S[j][:2]) if w != v][0]
                        S[j] = (v, a ^ b, c); S.pop(i); changed = True; break
                    vec[v] = i
                if changed: break
            if changed: break
    return S

def flip(S, rng):
    n = len(S)
    for _ in range(100):
        i = rng.randrange(n)
        l, m, c = S[i]
        v = rng.choice(span3(l, m))
        cands = [j for j in range(n) if j != i and v in span3(*S[j][:2])]
        if not cands: continue
        j = rng.choice(cands)
        m1 = rng.choice([w for w in span3(l, m) if w != v])
        m2 = rng.choice([w for w in span3(*S[j][:2]) if w != v])
        c2 = S[j][2]
        # v^m1 c + v^m2 c2 = v^(m1+m2) c + v^m2 (c+c2)
        S[i] = (v, m1 ^ m2, c)
        S[j] = (v, m2, c ^ c2)
        return
    
def plus(S, rng):
    i, j = rng.sample(range(len(S)), 2)
    l, m, c = S[i]; l2, m2, c2 = S[j]
    # l^m c = (l+l2)^m c + l2^m c
    S[i] = (l ^ l2, m, c); S.append((l2, m, c))
    return S

def search(S0, verify, target, seconds, seed, plateau=300000):
    rng = random.Random(seed)
    S = reduce(list(S0)); best = list(S); t0 = time.time(); steps = 0; last = 0
    while time.time() - t0 < seconds:
        flip(S, rng); steps += 1
        S = reduce(S)
        if len(S) < len(best):
            if verify(S):
                best = list(S); last = steps
                print(f'seed {seed} rank {len(S)} step {steps} t={time.time()-t0:.0f}', flush=True)
                if len(best) <= target: return best
            else:
                print('VERIFY FAIL', flush=True); S = list(best)
        if steps - last > plateau:
            S = plus(list(best), rng); last = steps
    return best
