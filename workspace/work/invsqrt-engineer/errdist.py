import numpy as np
from fractions import Fraction
d = np.load('work/invsqrt-engineer/base/syed_bits.npz'); masks = d['masks']; base = d['base']; R = int(d['R'])
ang = np.array([float(Fraction(a)) for a in d['angles']])
xs = np.arange(1, len(masks))
bits = ((masks[1:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(np.float64)
ph = (base[1:] * 0.25 + bits @ ang) / 2
err = ((ph - 1/np.sqrt(xs) + 0.5) % 1.0 - 0.5)
tol = 2.0**-24/np.sqrt(xs); r = np.abs(err)/tol
for k in range(0, 22):
    m = (xs >= 2**k) & (xs < 2**(k+1))
    if m.any():
        i = np.argmax(r[m])
        print(k, f'max {r[m].max():.4f} at x={xs[m][i]}  mean {r[m].mean():.3f}  n>{0.9}: {(r[m]>0.9).sum()}')
