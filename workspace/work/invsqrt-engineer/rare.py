import numpy as np
d = np.load('work/invsqrt-engineer/base/syed_bits.npz'); masks = d['masks']; R = int(d['R'])
bits = ((masks[:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(bool)
for r in list(range(9, 15)) + list(range(33, 41)):
    xs = np.flatnonzero(bits[:, r]); xs = xs[xs > 0]
    print(r, d['angles'][r][:12], len(xs), 'min', xs.min(), 'max', xs.max(), 'sample', xs[:8], xs[-5:])
# joint: for each pair (q28 r, q50 r') same nominal angle, overlap of support
from fractions import Fraction
ang = [float(Fraction(a)) for a in d['angles']]
for r in range(15):
    for r2 in range(15, 41):
        if abs(np.log2(ang[r]) - np.log2(ang[r2])) < 0.01:
            both = (bits[:, r] & bits[:, r2]).sum()
            print('same angle', r, r2, f'{ang[r]:.3e}', 'both', both, 'n1', bits[:, r].sum(), 'n2', bits[:, r2].sum())
