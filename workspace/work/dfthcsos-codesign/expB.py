"""Exact per-row supports: continuous refit of the two-body vectors restricted to their top-s orbitals
(u = mask*x/|mask*x|), against the same refit without a mask; then exact-dead words on the log-depth
tree and on a co-occurrence-ordered tree.  expB.py S[,S..] ITERS
"""
import sys, time
sys.path.insert(0, 'work/dfthcsos-codesign'); sys.path.insert(0, 'work/dfthcsos-factorizer')
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import numpy as np
import jax
jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, quantize, fastfit, dc, encode

z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
Wd = z['angle_words'].astype(np.int64); E = np.asarray(z['tree_edges']); brot = 8
w0 = jnp.asarray(z['W'], jnp.float64); R, B, C = w0.shape; N = 76
tg = fastobj.Target()
def signed(x): return ((x + 64) % 256) - 64
u0 = np.asarray(quantize.decode(jnp.asarray(signed(Wd[N:]) / 128.0), E, N))
iters = int(sys.argv[2])
def e2u(x, w, mask):
    u = x * mask; u = u / jnp.linalg.norm(u, axis=1, keepdims=True)
    return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u.reshape(R, B, N), w, tg), tg, True), 1e-30))
def fit(mask):
    mk = jnp.asarray(mask, jnp.float64)
    x, w = fastfit.lbfgs(lambda p: e2u(p[0], p[1], mk), (jnp.asarray(u0) * mk, w0), iters)
    return 1e3 * float(jax.jit(e2u)(x, w, mk)), np.asarray(x * mk), w

def dead_frac(x, edges):
    u = x / np.linalg.norm(x, axis=1, keepdims=True)
    th = encode.signed_angles(u, edges)            # theta/pi per edge
    words = np.mod(np.round(th * 128).astype(np.int64), 256)
    mg, v = dc.mags(words, edges, brot)
    return (mg < 1e-9).mean(), mg

def cooc_tree(mask):
    """log-depth tree over orbitals re-ordered by the Fiedler vector of support co-occurrence (root 0)."""
    Mf = mask.astype(float); Cm = Mf.T @ Mf
    Lp = np.diag(Cm.sum(1)) - Cm
    f = np.linalg.eigh(Lp)[1][:, 1]
    order = [0] + [int(i) for i in np.argsort(f) if i != 0]
    base = encode.log_depth_tree(N)
    return np.array([[order[p], order[c]] for p, c in base])

t0 = time.time()
e_full, xf, _ = fit(np.ones((R * B, N), bool))
df, _ = dead_frac(xf, E)
print(f'no mask: e2 {e_full:.4f} mHa after {iters} its; exact-dead words {df:.3f} ({time.time()-t0:.0f}s)', flush=True)
for s in [int(v) for v in sys.argv[1].split(',')]:
    idx = np.argsort(-np.abs(u0), axis=1)[:, :s]
    mask = np.zeros((R * B, N), bool); np.put_along_axis(mask, idx, True, axis=1)
    e_s, xs, _ = fit(mask)
    dl, _ = dead_frac(xs, E)
    T2 = cooc_tree(mask); dl2, _ = dead_frac(xs, T2)
    np.savez(f'work/dfthcsos-codesign/supp_s{s}.npz', x=xs, mask=mask, tree2=T2)
    print(f's {s}: e2 {e_s:.4f} mHa (price vs no mask {e_s**2 - e_full**2:.1f} mHa^2 continuous); '
          f'exact-dead words log tree {dl:.3f}, cooc tree {dl2:.3f} ({time.time()-t0:.0f}s)', flush=True)
