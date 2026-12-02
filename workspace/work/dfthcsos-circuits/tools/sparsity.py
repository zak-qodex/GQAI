"""How sparse are the decoded vectors? Component-magnitude statistics per row (two-body rows)."""
import sys
import numpy as np
z = np.load(sys.argv[1], allow_pickle=False)
w = z['angle_words'].astype(np.int64); E = z['tree_edges']; brot = int(sys.argv[2])
D, n = w.shape
v = np.zeros((D, n + 1)); v[:, 0] = 1
for t, (p, c) in enumerate(E):
    th = w[:, t] * (np.pi / (1 << (brot - 1)))
    a, b = v[:, p].copy(), v[:, c].copy()
    v[:, p] = np.cos(th) * a - np.sin(th) * b
    v[:, c] = np.sin(th) * a + np.cos(th) * b
two = v[76:]
for thr in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3):
    cnt = (np.abs(two) >= thr).sum(1)
    print(f"components >= {thr}: mean {cnt.mean():.1f}, median {np.median(cnt):.0f}, max {cnt.max()}")
R = z['U'].shape[0]; B = z['U'].shape[1]
g = np.abs(two.reshape(R, B, -1)) ** 2
mass = g.sum(1)  # per group orbital mass
for r in range(R):
    m = np.sort(mass[r])[::-1]; c = np.cumsum(m) / m.sum()
    print(f"group {r}: orbitals holding 99% / 99.9% of mass: {np.searchsorted(c, 0.99)+1} / {np.searchsorted(c, 0.999)+1}")
