import sys, numpy as np
sys.path[:0] = ['work/dqi-arithmetic/gadgets', 'work/dqi-arithmetic/search']
import kickmix as km
from test_bilinear import test
from formulas import mul12_terms, mulE_terms, scalar_pair_terms, e_mul, f_mul
vf = np.vectorize(f_mul); ve = np.vectorize(e_mul)
print('mul12 rank', len(mul12_terms()), test(mul12_terms(), 12, 12, 12, lambda a, b: vf(a, b)))
print('mulE rank', len(mulE_terms()), test(mulE_terms(), 24, 24, 24, lambda a, b: ve(a, b)))
P = scalar_pair_terms(mul12_terms(), 12)
print('pair12x24 rank', len(P), test(P, 12, 24, 24, lambda t, x: vf(t, x & 4095) | (vf(t, x >> 12) << 12)))
