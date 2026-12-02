import sys, numpy as np, time
sys.path.insert(0, 'work/dfthcsos-factorizer')
import treelib as tl
from dfthcsos.verify import load_inputs
from dfthcsos.scoreinfra.dfthc_math import evaluate_dfthc_vectors
sys.path.insert(0, 'external/starter-kit/starter_kit/starter/task2_angles')
from trees import log_depth_tree_edges, path_tree_edges
path = sys.argv[1]; brot = int(sys.argv[2]) if len(sys.argv) > 2 else 8
inp = load_inputs(path)
U = np.asarray(inp.params['U'], float); R, B, N = U.shape
u = U.reshape(-1, N); u = u / np.linalg.norm(u, axis=1, keepdims=True)
w = inp.w
wt_l1 = np.abs(w).sum(2).reshape(-1)
wt_l2 = np.sqrt((w ** 2).sum(2)).reshape(-1)
h1p_vecs = None
def evaluate(two_body):
    # one-body rows: exact eigenvectors (unrounded) to isolate the two-body error
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_x, build_h1_prime
    X = reconstruct_x(two_body.reshape(R, B, N), w); X = np.tril(X) + np.swapaxes(np.tril(X, -1), -1, -2)
    ref = inp.ref
    h1 = ref['oei'] - 0.5 * np.einsum('prrq->pq', ref['tei'])
    _, vec = np.linalg.eigh(build_h1_prime(h1, inp.S, inp.beta_1, ref['electrons'], inp.W, X))
    m = evaluate_dfthc_vectors(np.vstack([vec.T, two_body]), w, inp.W, inp.S, inp.beta_1, ref, energy_upper=inp.energy_upper)
    return m
t0 = time.time(); m0 = evaluate(u); print('continuous error_2 %.4f mHa (%.0fs)' % (1e3 * m0['error_2'], time.time() - t0), flush=True)
trees = {'log': log_depth_tree_edges(N)}
for name, wt in [('huff_l1', wt_l1), ('huff_l2', wt_l2), ('huff_1', np.ones(len(u)))]:
    mass = wt @ (u ** 2)
    trees[name] = tl.huffman_tree(mass); tl.check_tree(trees[name], N)
mass = wt_l1 @ (u ** 2); p = mass / mass.sum(); print('mass entropy bits %.3f (log2 N = %.3f)' % (-(p * np.log2(p)).sum(), np.log2(N)))
step = 1 << (brot - 1)
for name, e in trees.items():
    th = tl.tree_angles(u, e)
    q = np.round(th * step) / step
    v = tl.decode(q, e); v /= np.linalg.norm(v, axis=1, keepdims=True)
    s = tl.sensitivity(u, e, wt_l1)
    m = evaluate(v)
    print('%-8s sens %.4g  naive-rounded error_2 %.4f mHa  penalty %.1f mHa^2  zero-words %.3f' % (
        name, s, 1e3 * m['error_2'], 1e6 * (m['error_2'] ** 2 - m0['error_2'] ** 2), (np.round(th * step) % (2 * step) == 0).mean()), flush=True)
