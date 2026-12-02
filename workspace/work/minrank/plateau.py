"""Rank distribution of the neighbours of the original rank-8 representation."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import Counter
import numpy as np
from mrnb import load, rk
for g in sys.argv[1:]:
    n, d, r0, M0, K = load(f'work/minrank/inst/g{g}.txt')
    single = Counter(int(rk(M0 ^ K[i])) for i in range(d))
    rng = np.random.default_rng(1)
    pairs = Counter(int(rk(M0 ^ K[rng.integers(d)] ^ K[rng.integers(d)])) for _ in range(20000))
    kr = Counter(int(rk(K[i])) for i in range(d))
    print(f'g{g}: rank of M8+K_i over {d} kernel basis vectors: {sorted(single.items())}')
    print(f'      M8+K_i+K_j (20000 random pairs): min {min(pairs)}  {sorted(pairs.items())[:4]}')
    print(f'      ranks of kernel basis vectors themselves: min {min(kr)} {sorted(kr.items())[:4]}')
