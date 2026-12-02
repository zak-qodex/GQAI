"""Re-fit rotation angles to maximise the absolute min margin min_x (tol(x) - |err(x)|),
which is what sets the verifier's rotation eps.  Works in units of 2^-40 turns.

usage: lp.py bits.npz [drop r1,r2,...]   (dropped rotations are removed from the circuit)
Writes bits_newang.npy (angles in half turns, one per rotation; dropped ones = 0).
"""
import sys, math, numpy as np
from fractions import Fraction
from scipy.optimize import linprog

d = np.load(sys.argv[1]); masks = d['masks']; base = d['base']; R = int(d['R'])
drop = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 and sys.argv[2] else []
ang = np.array([float(Fraction(a)) for a in d['angles']])
N = len(masks) - 1; xs = np.arange(1, N + 1)
bits = ((masks[1:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(np.float64)
S = 2.0 ** 40
tgt = 1 / np.sqrt(xs.astype(np.float64))
ph0 = (base[1:] * 0.25 + bits @ ang) / 2
err0 = ((ph0 - tgt + 0.5) % 1.0 - 0.5)
tol = 2.0 ** -24 / np.sqrt(xs)
m_old = (tol - np.abs(err0)).min()
for r in drop:
    err0 = err0 - bits[:, r] * ang[r] / 2
err0 *= S; tol *= S
keep = [r for r in range(R) if r not in drop]
EXTRA = [int(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 and sys.argv[3] else []
xb = ((xs[:, None] >> np.array(EXTRA, dtype=np.int64)[None, :]) & 1).astype(np.float64) if EXTRA else np.zeros((N, 0))
Bk = np.hstack([bits[:, keep], xb]); nk = Bk.shape[1]


def solve(idx):
    A = np.vstack([np.hstack([Bk[idx], np.ones((len(idx), 1))]),
                   np.hstack([-Bk[idx], np.ones((len(idx), 1))])])
    b = np.concatenate([tol[idx] - err0[idx], tol[idx] + err0[idx]])
    c = np.zeros(nk + 1); c[-1] = -1
    return linprog(c, A_ub=A, b_ub=b, bounds=[(-4e6, 4e6)] * nk + [(None, None)], method='highs')


marg0 = tol - np.abs(err0)
idx = np.unique(np.concatenate([np.argsort(marg0)[:3000], np.argsort(-np.abs(err0) / tol)[:3000],
                                np.arange(0, N, 997)]))
for it in range(60):
    res = solve(idx)
    if res.status != 0:
        print('LP failed', res.message); sys.exit(1)
    da, t = res.x[:-1], res.x[-1]
    e = err0 + Bk @ da
    marg = tol - np.abs(e)
    print(f'it {it} n={len(idx)} lp_t={t / S:.4e} true_min_margin={marg.min() / S:.4e} '
          f'max err/tol={np.max(np.abs(e) / tol):.5f}', flush=True)
    if marg.min() >= t - 1e-3:
        break
    idx = np.unique(np.concatenate([idx, np.argsort(marg)[:1000]]))


def rot_cost(m, n):
    eps = math.pi * m / n
    return n * (0.56 * math.log2(1 / eps) + 5.3) / 4


print(f'old: {R} rotations, margin {m_old:.4e}, Toffoli-eq {rot_cost(m_old, R):.2f}')
print(f'new: {nk} rotations, margin {marg.min() / S:.4e}, Toffoli-eq {rot_cost(marg.min() / S, nk):.2f}')
print("extra dalpha (2^-40 turn units)", res.x[len(keep):-1])
newang = np.zeros(R)
for j, r in enumerate(keep):
    newang[r] = ang[r] + 2 * da[j] / S
np.save(sys.argv[1].replace('.npz', '_newang.npy'), newang)
