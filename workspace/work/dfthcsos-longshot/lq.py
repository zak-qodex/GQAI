"""Progressive rounding of two-body Givens angles with the fast objective (own code; algorithm after
marculera's quantize.py / ahmedberatozer's staged rounding: freeze highest-impact angles, L-BFGS refit
of the free angles and w between stages).

    myquant.py IN.npz OUT.npz --brot 7 --iters 2000 [--free 0.7,0.5,...] [--kappa 2e-5] [--smart]
Prints error_2 after every stage. OUT holds words (R*B, 75, signed gauge), w (R,B,C), brot.
"""
import argparse, sys, time
import numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer'); sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import jax
jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, encode, quantize, fastfit, onebody

FREE = (0.7, 0.5, 0.35, 0.25, 0.17, 0.11, 0.07, 0.045, 0.03, 0.02, 0.012, 0.006, 0.0)

ap = argparse.ArgumentParser()
ap.add_argument('inp'); ap.add_argument('out')
ap.add_argument('--brot', type=int, default=7)
ap.add_argument('--iters', type=int, default=2000)
ap.add_argument('--final-iters', type=int, default=4000)
ap.add_argument('--pre-iters', type=int, default=0, help='continuous L-BFGS before rounding')
ap.add_argument('--free', type=str)
ap.add_argument('--kappa', type=float, default=2e-5)
ap.add_argument('--probes', type=int, default=8)
ap.add_argument('--smart', action='store_true')
ap.add_argument('--tol', type=float, default=1e-8)
ap.add_argument('--polish', type=int, default=0)
ap.add_argument('--polish-k', type=int, default=256)
ap.add_argument('--polish-iters', type=int, default=300)
ap.add_argument('--save-cont', type=str)
ap.add_argument('--load-cont', type=str)
a = ap.parse_args()

z = np.load(a.inp); U = np.asarray(z['U'], float); w = jnp.asarray(z['W'], jnp.float64)
R, B, N = U.shape
edges = encode.log_depth_tree(N)
tg = fastobj.Target(tol=a.tol)
scale = float(1 << (a.brot - 1))

def e2(th, w, exact=False):
    u = quantize.decode(th, edges, N).reshape(R, B, N)
    return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u, w, tg), tg, exact), 1e-30))
def dpen(w):
    return 0.5 * jnp.sum(jnp.sum(jnp.abs(w), axis=1) ** 2 - jnp.sum(w, axis=1) ** 2)
def cost(th, w):
    return e2(th, w) + a.kappa * dpen(w)
e2x = jax.jit(lambda th, w: e2(th, w, True))

# residual (for curvature probes): D(A^T A - T)D, dense
Tt = tg.Tt
def resid(th, w):
    u = quantize.decode(th, edges, N).reshape(R, B, N)
    At = fastobj.At_of(u, w, tg)
    return At.T @ At - Tt
@jax.jit
def curvature(th, w, key):
    _, vjp = jax.vjp(lambda t: resid(t, w), th)
    def one(k):
        return vjp(jax.random.normal(k, Tt.shape))[0] ** 2
    return jnp.mean(jax.vmap(one)(jax.random.split(key, a.probes)), axis=0)
grad_half = jax.jit(jax.grad(lambda th, w: 0.5 * jnp.sum(resid(th, w) ** 2)))

theta = encode.signed_angles(U.reshape(-1, N), edges)
t0 = time.time()
print(f'start e2 {1e3*float(e2x(jnp.asarray(theta), w)):.4f} mHa  shape {R}x{B}x{w.shape[2]} brot {a.brot}', flush=True)
if a.pre_iters:
    th, w = fastfit.lbfgs(lambda p: cost(p[0], p[1]), (jnp.asarray(theta), w), a.pre_iters)
    theta = np.asarray(th)
    print(f'pre-fit e2 {1e3*float(e2x(th, w)):.4f} mHa ({time.time()-t0:.0f}s)', flush=True)
if a.load_cont:
    zc = np.load(a.load_cont); theta = zc['theta']; w = jnp.asarray(zc['w'])
    print(f'loaded continuous point e2 {1e3*float(e2x(jnp.asarray(theta), w)):.4f} mHa', flush=True)
if a.save_cont:
    np.savez(a.save_cont, theta=theta, w=np.asarray(w))

frozen = np.zeros(theta.shape, bool); qv = np.zeros_like(theta)
key = jax.random.key(0)
sched = tuple(float(x) for x in a.free.split(',')) if a.free else FREE
for st, free in enumerate(sched):
    cur = np.where(frozen, qv, theta)
    need = int(round((1 - free) * theta.size)) - int(frozen.sum())
    if need > 0:
        key, sub = jax.random.split(key)
        c = np.asarray(curvature(jnp.asarray(cur), w, sub))
        if a.smart:
            g = np.asarray(grad_half(jnp.asarray(cur), w))
            lo, hi = np.floor(cur * scale) / scale, np.ceil(cur * scale) / scale
            hl = 2 * g * (lo - cur) + c * (lo - cur) ** 2; hh = 2 * g * (hi - cur) + c * (hi - cur) ** 2
            q = np.where(hl <= hh, lo, hi); imp = c * (np.round(cur * scale) / scale - cur) ** 2
        else:
            q = np.round(cur * scale) / scale; imp = c * (q - cur) ** 2
        imp[frozen] = -np.inf
        pick = np.argsort(-imp, axis=None)[:need]
        frozen.flat[pick] = True; qv.flat[pick] = q.flat[pick]
    fm, fq = jnp.asarray(frozen, jnp.float64), jnp.asarray(qv)
    start = float(e2x(fm * fq + (1 - fm) * jnp.asarray(theta), w))
    its = a.final_iters if free == 0.0 else a.iters
    th, w = fastfit.lbfgs(lambda p: cost(fm * fq + (1 - fm) * p[0], p[1]), (jnp.asarray(theta), w), its)
    theta = np.asarray(th)
    end = float(e2x(fm * fq + (1 - fm) * th, w))
    print(f'stage {st:2d} frozen {frozen.mean():.4f}  e2 {1e3*start:8.4f} -> {1e3*end:8.4f} mHa  D {float(dpen(w)):.2f} ({time.time()-t0:.0f}s)', flush=True)

final = np.where(frozen, qv, theta)
np.savez(a.out + '.state.npz', theta=final, w=np.asarray(w), brot=a.brot)

# ---- polish: lattice local search (+-1 LSB moves predicted by gradient + Gauss-Newton diagonal,
#      applied in batches, w refit, accepted only if exact e2 drops). Own code.
if a.polish:
    step = 1.0 / scale
    cur = jnp.asarray(final); best_e = float(e2x(cur, w)); K = a.polish_k
    for it in range(a.polish):
        key, sub = jax.random.split(key)
        c = np.asarray(curvature(cur, w, sub)); g = np.asarray(grad_half(cur, w))
        dp = 2 * g * step + c * step ** 2; dm = -2 * g * step + c * step ** 2
        pred = np.minimum(dp, dm); sgn = np.where(dp <= dm, 1.0, -1.0)
        cand = np.argsort(pred, axis=None); cand = cand[pred.flat[cand] < 0]
        if cand.size == 0: print('polish: no predicted descent'); break
        while K >= 1:
            pick = cand[:K]
            new = np.asarray(cur).copy(); new.flat[pick] += sgn.flat[pick] * step
            nj = jnp.asarray(new)
            w2 = fastfit.lbfgs(lambda ww: cost(nj, ww), w, a.polish_iters)
            e = float(e2x(nj, w2))
            if e < best_e:
                print(f'polish {it:3d} K {K:5d} pred {pred.flat[pick].sum()*1e6:9.3f} mHa^2  e2 {1e3*best_e:.5f} -> {1e3*e:.5f} ({time.time()-t0:.0f}s)', flush=True)
                cur, w, best_e = nj, w2, e; K = int(K * 1.5) + 1; break
            K //= 2
        if K < 1: print('polish: converged'); break
    final = np.asarray(cur)
    np.savez(a.out + '.state.npz', theta=final, w=np.asarray(w), brot=a.brot)
raw = np.mod(np.round(final * scale).astype(np.int64), 1 << a.brot)
words = onebody.signed_gauge(raw, edges, a.brot)
th_w = jnp.asarray(((words + (1 << (a.brot - 2))) % (1 << a.brot) - (1 << (a.brot - 2))) / scale)
print(f'final words e2 {1e3*float(e2x(th_w, w)):.4f} mHa', flush=True)
np.savez(a.out, words=words, w=np.asarray(w), brot=a.brot)
print('saved', a.out)
