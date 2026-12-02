"""Quick numbers for the rejected families (pure numpy, relative error of y = M^-1/2 on M in [1,2) and [1,4))."""
import numpy as np
from numpy.polynomial import chebyshev as C
# (b) one global polynomial (constant coefficients): degree for max rel err < 2^-25
for lo, hi in ((1, 2), (1, 4)):
    M = np.linspace(lo, hi, 20001); f = M ** -0.5
    for deg in range(4, 30):
        c = C.chebfit(2 * (M - lo) / (hi - lo) - 1, f, deg)
        e = np.max(np.abs(C.chebval(2 * (M - lo) / (hi - lo) - 1, c) - f) / f)
        if e < 2 ** -25:
            print(f'global poly on [{lo},{hi}): degree {deg} (rel err {e:.2e})'); break
# (a) multipartite / pure tables: a segment of width 2^-a needs the 2nd-order term below budget
#     when the per-segment linear coefficient is a table value; with NO multiply at all the
#     table must also absorb the linear term -> segment width set by 1st order.
for name, order in (('linear term tabulated (no product)', 1), ('product kept, 2nd order dropped', 2)):
    for a in range(4, 26):
        h = 2.0 ** -a
        M = np.linspace(1, 2, 4097)
        # worst error of best degree-(order-1) fit on a segment of width h at M=1 (worst place)
        x = np.linspace(1, 1 + h, 2001); f = x ** -0.5
        c = np.polyfit(x - 1 - h / 2, f, order - 1)
        e = np.max(np.abs(np.polyval(c, x - 1 - h / 2) - f) / f)
        if e < 2 ** -26:
            print(f'{name}: segment 2^-{a} -> table address {a + 1} bits ({2 ** (a + 1)} entries)'); break
