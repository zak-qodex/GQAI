"""Dimensions of the tail problem: S = address functions live after the 10 tail HMRs,
O = the 10 erased outputs. Reports dim span(S,1), dim Quad(S), rank of O mod Quad(S)."""
import numpy as np

d = np.load('work/minrank/tail_43594.npz')
wires = list(d['wires']); T = d['T']
tab = {int(w): int(''.join(map(str, T[i][::-1])), 2) for i, w in enumerate(wires)}
MASK = (1 << 256) - 1
OUTS = [49, 32, 33, 34, 53, 35, 36, 38, 37, 39]
S = [w for w in tab if w not in OUTS]
print('S', S, len(S))


def rank(vs):
    b = {}
    for v in vs:
        while v:
            p = v.bit_length() - 1
            if p in b:
                v ^= b[p]
            else:
                b[p] = v
                break
    return len(b), b


def reduce(b, v):
    while v:
        p = v.bit_length() - 1
        if p in b:
            v ^= b[p]
        else:
            return v
    return 0


lin = [MASK] + [tab[w] for w in S]
print('dim span(S,1)', rank(lin)[0])
quad = list(lin) + [tab[a] & tab[b] for i, a in enumerate(S) for b in S[i + 1:]]
rq, bq = rank(quad)
print('dim Quad(S)', rq, ' D = 256 - dimQuad =', 256 - rq)
ro, _ = rank(quad + [tab[w] for w in OUTS])
print('rank O mod Quad(S)', ro - rq)
for w in OUTS:
    print('out', w, 'in Quad(S)?', reduce(bq, tab[w]) == 0)
# smoothness of S
for w in S:
    t = tab[w]
    tr = sum(((t >> a) & 1) != ((t >> (a + 1)) & 1) for a in range(255))
    print('S wire', w, 'transitions', tr, 'weight', bin(t).count('1'))
# address bits in span(S)?
_, bl = rank(lin)
for k in range(8):
    xk = sum(1 << a for a in range(256) if (a >> k) & 1)
    print('x%d in span(S,1):' % k, reduce(bl, xk) == 0)
