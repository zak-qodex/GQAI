import numpy as np, itertools
d = np.load('lut/table.npz'); T = d['T']; care = d['care']
X = np.arange(512)
def anf(tt):
    a = tt.copy().astype(np.uint8)
    for k in range(9):
        for m in range(512):
            if m >> k & 1: a[m] ^= a[m ^ (1 << k)]
    return a
def rank(rows):
    rows = [int(''.join(map(str, r)), 2) for r in rows]; b = []
    for v in rows:
        for x in b: v = min(v, v ^ x)
        if v: b.append(v)
    return len(b)
lin = [((X >> k) & 1)[care] for k in range(9)] + [np.ones(care.sum(), int)]
outs = [T[a][care] for a in range(len(T))]
print('rank(affine)', rank(lin), 'rank(affine+outputs)', rank(lin + outs))
pc = np.array([bin(m).count('1') for m in range(512)])
for a in range(len(T)):
    tt = np.where(T[a] < 0, 0, T[a])
    A = anf(tt); deg = pc[A == 1].max() if A.any() else 0
    print(d['OUT'][a], 'deg', deg, 'monomials', int(A.sum()), 'by deg', np.bincount(pc[A == 1], minlength=10)[2:])
