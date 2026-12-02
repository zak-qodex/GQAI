"""Antithetic twins for the heaviest rows at fixed B: in each group, the K weakest rows (by ||w_rb||) are
replaced by copies of the K heaviest rows; the pair gets half the weight each and is split to
theta +- step/2 (so the pair rounds to floor/ceil = a two-point cubature, with free weights per twin).
Writes U, W for lq.py.   twins.py CONT.npz OUT.npz K BROT"""
import sys, numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import encode
src, out, K, brot = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
NE = int(sys.argv[5]) if len(sys.argv) > 5 else 75   # split only the first NE tree angles (top levels)
z = np.load(src); th = z['theta'].copy(); w = z['w'].copy(); R, B, C = w.shape; N = 76
edges = encode.log_depth_tree(N); step = 1.0 / (1 << (brot - 1))
th = th.reshape(R, B, N - 1); wn = np.linalg.norm(w, axis=2)
dropped = 0.0
for r in range(R):
    o = np.argsort(wn[r]); weak, heavy = o[:K], o[::-1][:K]
    dropped += float((wn[r, weak] ** 2).sum())
    w[r, weak] = w[r, heavy] / 2; w[r, heavy] /= 2
    th[r, weak] = th[r, heavy]; th[r, weak, :NE] -= step / 2; th[r, heavy, :NE] += step / 2
print(f'K {K}: dropped weight^2 {dropped:.4f} of {float((wn**2).sum()):.4f}; weakest kept norm {np.sort(wn,1)[:, K].min():.4f}')
U = np.asarray(encode.decode if False else None) if False else None
# decode with the verifier's Givens tree (numpy)
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
U = reconstruct_u_vectors(th.reshape(R * B, N - 1), edges).reshape(R, B, N)
np.savez(out, U=U, W=w)
