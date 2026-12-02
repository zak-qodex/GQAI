"""Count angle words that cannot affect the decoded vector (rotation acting on two ~zero components)."""
import sys
import numpy as np
z = np.load(sys.argv[1], allow_pickle=False)
w = z['angle_words'].astype(np.int64); E = z['tree_edges']; brot = int(sys.argv[2])
D, n = w.shape
v = np.zeros((D, n + 1)); v[:, 0] = 1
dead = np.zeros((D, n), bool)
for t, (p, c) in enumerate(E):
    dead[:, t] = (np.abs(v[:, p]) < 1e-12) & (np.abs(v[:, c]) < 1e-12)
    th = w[:, t] * (np.pi / (1 << (brot - 1)))
    a, b = v[:, p].copy(), v[:, c].copy()
    v[:, p] = np.cos(th) * a - np.sin(th) * b
    v[:, c] = np.sin(th) * a + np.cos(th) * b
print("dead words", dead.sum(), "of", dead.size, "rows with any dead", dead.any(1).sum())
print("dead per column", dead.sum(0).tolist())
Wt = z['W']
print("zero-weight two-body rows", int((np.abs(Wt).sum(-1) == 0).sum()))
np.save(sys.argv[3], dead)
