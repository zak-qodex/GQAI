import numpy as np, sys
d = np.load('work/lookup-rebuild/table.npz')
T = d['T']; care = d['care']; INP = d['INP']
OUT = [j for j in range(62) if j == 22 or j >= 24]
X = np.arange(512)
print('unreachable addresses:', [format(m, '09b')[::-1] for m in X[~care]][:70])
for k in range(9):
    print('bit', k, 'q%d' % INP[k], 'ones on care', int(((X >> k) & 1)[care].sum()))
# group structure: which combos of bits are unreachable
for hb in [(6, 7, 8), (5, 6, 7, 8), (0, 1, 2)]:
    vals = {}
    for m in X:
        key = tuple((m >> b) & 1 for b in hb)
        vals.setdefault(key, [0, 0])[care[m]] += 1
    print(hb, vals)


def rank(rows):
    b = []
    for v in rows:
        for x in b:
            v = min(v, v ^ x)
        if v:
            b.append(v)
    return len(b)


def toint(v):
    return int(''.join(map(str, v[::-1])), 2)
aff = [toint(((X >> k) & 1)[care]) for k in range(9)] + [toint(np.ones(care.sum(), int))]
outs = [toint(T[j][care]) for j in OUT]
print('rank aff', rank(aff), 'rank aff+outs', rank(aff + outs))
