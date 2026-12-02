import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tailcore import *  # noqa
tab, S = load()
Sv = [tab[w] for w in S]
V = [tab[w] for w in OUTS]
d = np.load('work/minrank/tail_45691_b1.npz')
t2 = {int(w): int(''.join(map(str, d['T'][i][::-1])), 2) for i, w in enumerate(d['wires'])}
H = [15, 16, 17, 18, 19, 24, 20]
QS = quad_S(Sv)
for k in (5, 6):
    for sub in itertools.combinations(H, k):
        R, steps = closure(Sv, [t2[h] for h in sub], V, QS)
        if len(R):
            print(sub, len(R), steps)
R, steps = closure(Sv, [t2[h] for h in H], V, QS)
print('full', steps)
# intersection at step 0: which outputs combos
W = [MASK] + Sv + [t2[h] for h in H]
Q = Basis(W)
for i in range(len(W)):
    for j in range(i + 1, len(W)):
        Q.add(W[i] & W[j])
I = intersect(Q, V)
print('dim V cap Q0 =', len(I))
# express each I vector over the outputs
for v in I:
    B = {}
    # solve v = sum c_k V_k mod Q
    rows = []
    for k, o in enumerate(V):
        rows.append((Q.red(o), 1 << k))
    piv = {}
    for r, l in rows:
        while r:
            p = r.bit_length() - 1
            if p in piv:
                r ^= piv[p][0]; l ^= piv[p][1]
            else:
                piv[p] = (r, l); break
    r, l = Q.red(v), 0
    while r:
        p = r.bit_length() - 1
        r ^= piv[p][0]; l ^= piv[p][1]
    print('  combo of outputs', [OUTS[k] for k in range(10) if (l >> k) & 1])
