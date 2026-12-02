"""Where is the 7-bit rounding cost? Gauss-Newton diagonal x offset^2 at the continuous point, by angle."""
import sys, numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer'); sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import jax; jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, encode, quantize
z = np.load('work/dfthcsos-longshot/cont.npz'); th = z['theta']; w = jnp.asarray(z['w'])
R, B, C = w.shape; N = 76; edges = encode.log_depth_tree(N); tg = fastobj.Target(tol=1e-8)
def resid(t):
    u = quantize.decode(t, edges, N).reshape(R, B, N); At = fastobj.At_of(u, w, tg); return At.T @ At - tg.Tt
_, vjp = jax.vjp(resid, jnp.asarray(th))
f = jax.jit(lambda k: vjp(jax.random.normal(k, tg.Tt.shape))[0] ** 2)
c = np.mean([np.asarray(f(k)) for k in jax.random.split(jax.random.key(1), 16)], axis=0)
for brot in (8, 7):
    s = float(1 << (brot - 1)); off = np.round(th * s) / s - th
    imp = c * off ** 2; tot = imp.sum(); o = np.sort(imp.ravel())[::-1]; cs = np.cumsum(o) / tot
    print(f'brot {brot}: total {tot*1e6:.0f} mHa^2 (raw GN, uncompensated); share in top 0.1% {cs[96]:.3f}, 1% {cs[964]:.3f}, 10% {cs[9649]:.3f}')
    ce = c.mean(0); print('  mean curvature by edge (top 8 edges):', [(int(e), tuple(edges[e]), f'{ce[e]:.2e}') for e in np.argsort(-ce)[:8]])
    top = np.argsort(-imp, axis=None)[:97]; rows, cols = np.unravel_index(top, imp.shape)
    print('  top-97: distinct rows', len(set(rows)), ' edge index histogram', np.bincount(cols, minlength=75).nonzero()[0][:20], np.bincount(cols)[np.bincount(cols) > 0][:20])
wn = np.linalg.norm(np.asarray(w).reshape(R * B, C), axis=1)
print('row weight norm of top rows vs median:', np.round(wn[np.unique(rows)][:10], 3), np.median(wn))
print('edges 0..4:', edges[:5].tolist())
