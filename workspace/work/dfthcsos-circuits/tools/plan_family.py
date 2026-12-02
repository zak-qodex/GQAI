"""Plan products for every batch of a table with decomp.plan and print costs."""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import decomp

npz, brot, J, nl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ks = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else None
words = np.load(npz, allow_pickle=False)['angle_words'].astype(np.int64)
D, n = words.shape
K = -(-n // J)
pad = np.zeros((D, K * J), np.int64); pad[:, :n] = words
assert np.all(((pad >> (brot - 1)) ^ (pad >> (brot - 2))) & 1 == 0)
for k in (ks or range(K)):
    cur = pad[:, k*J:(k+1)*J]; prev = pad[:, (k-1)*J:k*J] if k else np.zeros_like(cur)
    delta = cur ^ prev
    bits = np.stack([(delta[:, j] >> b) & 1 for j in range(J) for b in range(brot - 1)], 1).astype(np.uint8)
    ac = decomp.anf_tensor(bits, nl)
    t0 = time.time()
    terms, prods, info = decomp.plan(ac)
    assert decomp.check_terms(ac, terms)
    A = ac.shape[0]
    cache = (A - 1 - (A - 1).bit_length()) + ((1 << nl) - 1 - nl)
    print(k, "products", prods, "cache", cache, "total", prods + cache, info, f"{time.time()-t0:.1f}s", flush=True)
