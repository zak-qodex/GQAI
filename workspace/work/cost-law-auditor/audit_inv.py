import kickmix as km
from fractions import Fraction
c = km.Circuit.from_file('external/datasets/heliosli__qcc-circuits-live/invsqrt.kmb')
cond_stack = 0
rows = []
for l in str(c).splitlines():
    if l.startswith('PUSH_CONDITION'): cond_stack += 1
    elif l.startswith('POP_CONDITION'): cond_stack -= 1
    elif l.startswith('Z_POW'):
        p = l.split(); a = Fraction(p[2])
        lvl = 'cliff' if a % Fraction(1,2) == 0 else ('T' if a % Fraction(1,4) == 0 else 'ROT')
        rows.append((lvl, ' if ' in l, cond_stack, l[:60]))
from collections import Counter
print(Counter((r[0], r[1], r[2] > 0) for r in rows))
for r in rows:
    if r[0] == 'ROT' and (r[1] or r[2]): print('conditional ROT', r)
