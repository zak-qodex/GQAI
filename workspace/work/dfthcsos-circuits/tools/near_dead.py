"""Words whose rotation acts on a parent component of magnitude < eps at decode time (nearly dead)."""
import sys
import numpy as np
z = np.load(sys.argv[1], allow_pickle=False)
w = z['angle_words'].astype(np.int64); E = z['tree_edges']; brot = int(sys.argv[2])
D, n = w.shape
v = np.zeros((D, n + 1)); v[:, 0] = 1
mag = np.zeros((D, n))
for t, (p, c) in enumerate(E):
    mag[:, t] = np.abs(v[:, p])
    th = w[:, t] * (np.pi / (1 << (brot - 1)))
    a, b = v[:, p].copy(), v[:, c].copy()
    v[:, p] = np.cos(th) * a - np.sin(th) * b
    v[:, c] = np.sin(th) * a + np.cos(th) * b
for eps in (1e-12, 1e-3, 3e-3, 1e-2, 3e-2):
    d = mag < eps
    print(f"eps {eps:g}: nearly-dead {d.mean()*100:.1f}% of words (one-body rows {d[:76].mean()*100:.1f}%)")
np.save(sys.argv[3], mag)
