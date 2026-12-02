import numpy as np
d = np.load('work/invsqrt-engineer/base/syed_bits.npz'); masks = d['masks'][1:]; R = int(d['R'])
bits = ((masks[:, None] >> np.arange(R - 1, -1, -1, dtype=np.uint64)[None, :]) & 1).astype(np.int64)
Vs = sum(bits[:, r] << r for r in range(15))          # unit 2^-17 half turn
Vf = sum(bits[:, r] << (r - 15) for r in range(15, 41))  # unit 2^-35
lo8 = Vs & 255
L = Vf + (lo8 << 18)
print('Vf max', Vf.max(), '< 2^26?', Vf.max() < 2**26, 'Vf top-8 nonzero frac', ((Vf >> 18) > 0).mean())
carry = L >> 26
print('carry counts', np.bincount(carry))
xs = np.arange(1, len(masks) + 1)
print('x with carry (first)', xs[carry > 0][:10], 'n', (carry > 0).sum())
