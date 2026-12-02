"""error_1 of the live h1' with one-body rows rounded at 8 and 7 bits (marculera's onebody.refresh, Apache-2.0)."""
import sys, numpy as np, time
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import encode, onebody
from refine import Problem
from paths import SHIFTS
from dfthcsos.scoreinfra.reference import check_fcidump, load_reference
from dfthcsos.verify import native_inputs
z = np.load('best/dfthcsos/dfthcsos/submission.npz'); N = 76
edges = z['tree_edges']; brot = int(z['brot'])
u = encode.decode(z['angle_words'][N:], edges, brot).reshape(z['W'].shape[0], z['W'].shape[1], N)
ref = load_reference(check_fcidump())
w, W, S, beta = native_inputs({k: z[k] for k in ('U', 'W', 'H2_I', 'H1_I', 'Hsym_lower')})
p = Problem(u, w, ref, S, beta); h1p = p.h1(W)
print('live one-body e1 (rows as shipped, ascending assign):', onebody.error(z['angle_words'][:N], h1p, edges, brot))
for b in (8, 7):
    t = time.time(); k = onebody.refresh(h1p, edges, b, kicks=40)
    print(f'brot {b}: e1 {1e3*onebody.error(k, h1p, edges, b):.3f} mHa ({time.time()-t:.0f}s)', flush=True)
    np.save(f'work/dfthcsos-longshot/one{b}.npy', k)
