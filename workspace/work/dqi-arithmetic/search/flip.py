"""Flip-graph random walk (Kauers-Moosbauer) for GF(2) bilinear decompositions.
A scheme is a list of rank-1 terms (a,b,c). Flip: terms sharing a factor in slot s:
 (a,b,c),(a,b',c') -> (a,b+b',c),(a,b',c'+c) etc. Reduction: if two terms share two factors, merge.
"""
import random, sys, time
from collections import defaultdict

def reduce_scheme(S):
    # merge terms sharing two factors; drop zero terms
    changed = True
    while changed:
        changed = False
        S = [t for t in S if t[0] and t[1] and t[2]]
        for p in range(3):
            q, r = [(1,2),(0,2),(0,1)][p]
            seen = {}
            for idx, t in enumerate(S):
                key = (t[q], t[r])
                if key in seen:
                    j = seen[key]
                    u = list(S[j]); u[p] ^= t[p]
                    S[j] = tuple(u)
                    S.pop(idx)
                    changed = True
                    break
                seen[key] = idx
            if changed: break
    return S

def flip_once(S, rng):
    # pick random slot and pair sharing that factor
    n = len(S)
    for _ in range(50):
        s = rng.randrange(3)
        i = rng.randrange(n)
        cands = [j for j in range(n) if j != i and S[j][s] == S[i][s]]
        if not cands: continue
        j = rng.choice(cands)
        o1, o2 = [(1,2),(0,2),(0,1)][s]
        if rng.random() < 0.5: o1, o2 = o2, o1
        ti, tj = list(S[i]), list(S[j])
        # ti = a x b x c ; tj = a x b' x c' : ti+tj = a x b x (c+c') + a x (b+b') x c'
        ti[o2] ^= tj[o2]
        tj[o1] ^= ti[o1]
        S[i], S[j] = tuple(ti), tuple(tj)
        return True
    return False

def plus_transition(S, rng):
    # split a term: a x b x c = a x b x c ... introduce (a,b,c) -> (a, b, c) + (a', b, c) + (a+a', b, c)?  rank +1 move
    i, j = rng.sample(range(len(S)), 2)
    a, b, c = S[i]; a2, b2, c2 = S[j]
    # a x b x c + a2 x b2 x c2 = (a+a2) x b x c + a2 x (b + b2) x c ... standard: write a2 x b2 x c2 + a2 x b x c - a2 x b x c
    S[i] = (a ^ a2, b, c)
    S[j] = (a2, b2, c2)
    S.append((a2, b, c))
    # check: (a+a2) b c + a2 b c = a b c  OK
    return S

def search(S0, verify, target, seconds, seed, plateau=200000):
    rng = random.Random(seed)
    S = reduce_scheme(list(S0))
    best = list(S)
    t0 = time.time(); steps = 0; last = 0
    while time.time() - t0 < seconds:
        flip_once(S, rng)
        steps += 1
        if steps % 1 == 0:
            n0 = len(S)
            S = reduce_scheme(S)
            if len(S) < len(best):
                assert verify(S)
                best = list(S); last = steps
                print(f'seed {seed} rank {len(S)} at step {steps} t={time.time()-t0:.0f}s', flush=True)
                if len(best) <= target: return best
        if steps - last > plateau:
            S = plus_transition(list(best), rng); last = steps
    return best
