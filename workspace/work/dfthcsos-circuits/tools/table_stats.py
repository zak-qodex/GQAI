"""Statistics of an angle-word table: zeros, distinct values, sign-redundancy, per-batch delta."""
import sys
import numpy as np
z = np.load(sys.argv[1], allow_pickle=False)
print({k: z[k].shape for k in z.files})
w = z['angle_words'].astype(np.int64)
brot = int(sys.argv[2])
D, n = w.shape
print("D", D, "angles", n, "max", w.max())
top = (w >> (brot - 1)) & 1; nxt = (w >> (brot - 2)) & 1
print("bit top==next fraction", (top == nxt).mean())
print("zero fraction", (w == 0).mean())
vals, cnt = np.unique(w, return_counts=True)
print("most common words", list(zip(vals[np.argsort(-cnt)][:12], np.sort(cnt)[::-1][:12])))
zc = (w == 0).mean(axis=0)
print("per-column zero fraction (first 75):", np.round(zc, 2).tolist())
print("per-row zero count hist", np.bincount((w == 0).sum(axis=1))[:80].tolist())
print("tree_edges", z['tree_edges'][:10].tolist())
