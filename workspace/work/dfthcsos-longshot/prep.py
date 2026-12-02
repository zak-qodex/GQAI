"""Decode the live (public) 8-bit table into continuous inputs for re-rounding: U (R,B,N) two-body unit rows, W."""
import numpy as np, sys
sys.path.insert(0, 'google-verifiable-quantum-circuit-compilation/verifiers')
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
z = np.load('best/dfthcsos/dfthcsos/submission.npz')
w = z['W']; R, B, C = w.shape; N = 76; brot = int(z['brot'])
u = reconstruct_u_vectors(z['angle_words'] / (1 << (brot - 1)), z['tree_edges'])
U = u[N:].reshape(R, B, N)
D = 0.5 * np.sum(np.sum(np.abs(w), axis=1) ** 2 - np.sum(w, axis=1) ** 2)
print('shape', w.shape, 'D(w)', D, 'tree is log-depth:', end=' ')
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit'); import encode
print(np.array_equal(encode.log_depth_tree(N), z['tree_edges']))
np.savez('work/dfthcsos-longshot/live_in.npz', U=U, W=w)
