import sys, random
sys.path.insert(0, '.')
from tensors import *
from flip import search
which = sys.argv[1]; secs = float(sys.argv[2]); seed = int(sys.argv[3]); target = int(sys.argv[4])
if which == 'gf8':
    nx, ny = 3, 3
    f = lambda i, j: gf_mul(1 << i, 1 << j, 0xB)
elif which == 'gf8pair':
    nx, ny = 3, 6
    def f(i, j):
        p = gf_mul(1 << i, 1 << (j % 3), 0xB)
        return p << (3 * (j // 3))
elif which == 'gf8triple':
    nx, ny = 3, 9
    def f(i, j):
        return gf_mul(1 << i, 1 << (j % 3), 0xB) << (3 * (j // 3))
elif which == 'gf16':
    nx, ny = 4, 4
    f = lambda i, j: gf_mul(1 << i, 1 << j, 0x13)
elif which == 'gf64':
    nx, ny = 6, 6
    f = lambda i, j: gf_mul(1 << i, 1 << j, 0x43)
T = tensor_of_map(nx, ny, f)
verify = lambda S: eval_terms(S, nx, ny) == T
S0 = naive_terms(T)
print(which, 'naive', len(S0))
best = search(S0, verify, target, secs, seed)
print('FINAL', len(best), best)
