import sys, numpy as np, math
from fractions import Fraction
d = np.load(sys.argv[1]); masks = d['masks']; base = d['base']; R = int(d['R'])
ang = [Fraction(a) for a in d['angles']]
N = len(masks) - 1
xs = np.arange(1, N + 1)
bits = ((masks[1:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(np.float64)  # r=0 is MSB
angf = np.array([float(a) for a in ang])
ph_half = base[1:].astype(np.float64) * 0.25 + bits @ angf
ph = (ph_half / 2) % 1.0
tgt = (1 / np.sqrt(xs.astype(np.float64))) % 1.0
err = (ph - tgt + 0.5) % 1.0 - 0.5
tol = 2.0**-24 / np.sqrt(xs)
print('N', N, 'max err/tol', np.max(np.abs(err) / tol), 'at', xs[np.argmax(np.abs(err)/tol)])
print('min margin abs', np.min(tol - np.abs(err)))
print('bit usage', bits.mean(axis=0).round(3))
