import sys, numpy as np
from fractions import Fraction
d = np.load(sys.argv[1]); masks = d['masks']; base = d['base']; R = int(d['R'])
ang = np.array([float(Fraction(a)) for a in d['angles']])
N = len(masks) - 1; xs = np.arange(1, N + 1)
bits = ((masks[1:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(np.float64)
tgt = 1 / np.sqrt(xs.astype(np.float64))
ph = (base[1:] * 0.25 + bits @ ang) / 2
err = ((ph - tgt + 0.5) % 1.0 - 0.5)
tol = 2.0 ** -24 / np.sqrt(xs)
m = tol - np.abs(err)
o = np.argsort(m)
print('min margin', m[o[0]])
for k in [1.5, 2, 3, 5, 10]:
    print(f'#x with margin < {k}x min:', (m < k * m[o[0]]).sum())
for i in o[:40]:
    print(xs[i], f'{m[i]:.3e}', f'err/tol {err[i]/tol[i]:+.4f}', 'oct', int(np.log2(xs[i])))
np.save('margin/err.npy', err)
