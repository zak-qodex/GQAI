"""Continuous screening fits at (R, 143, C) with R*C ~ 351 (own code). Warm start: merge the 9 groups of
marculera's adam_9x143x40 (Apache-2.0) exactly (block-diagonal weights), keep the 143 vectors of largest
weight norm per merged group, prune/pad columns to C, then optax L-BFGS on e2 + kappa D(w) (fastobj).
Finally optimize the offsets W (refine.py) with exact one-body eigenvectors and report e1, e2, lambda_eff.

    screen_rc.py R C OUT.npz [--iters 4000]
"""
import argparse, json, sys, time
import numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer'); sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import jax
jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, fastfit

ap = argparse.ArgumentParser(); ap.add_argument('R', type=int); ap.add_argument('C', type=int); ap.add_argument('out')
ap.add_argument('--iters', type=int, default=4000); ap.add_argument('--kappa', type=float, default=2e-5)
ap.add_argument('--src', default='external/marculera/compact_pipeline/adam_9x143x40.npz')
ap.add_argument('--B', type=int, default=143)
a = ap.parse_args()
z = np.load(a.src); U0, w0 = z['U'].astype(float), z['W'].astype(float)
R0, B0, N = U0.shape; C0 = w0.shape[2]
# split the 9 groups as evenly as possible into R merged groups
sizes = [R0 // a.R + (1 if i < R0 % a.R else 0) for i in range(a.R)]
U = np.zeros((a.R, a.B, N)); w = np.zeros((a.R, a.B, a.C)); g = 0
for r, s in enumerate(sizes):
    idx = list(range(g, g + s)); g += s
    Um = np.concatenate([U0[i] for i in idx])                     # (s*B0, N)
    wm = np.zeros((s * B0, s * C0))
    for k, i in enumerate(idx):
        wm[k * B0:(k + 1) * B0, k * C0:(k + 1) * C0] = w0[i]
    keep_b = np.argsort(-np.linalg.norm(wm, axis=1))[:a.B]
    Um, wm = Um[keep_b], wm[keep_b]
    if wm.shape[1] >= a.C:
        # best rank-C approximation of the merged weights' Gram (w w^T keeps the tensor if exact): SVD
        Uu, sv, Vt = np.linalg.svd(wm, full_matrices=False)
        wm = Uu[:, :a.C] * sv[:a.C]
    else:
        wm = np.concatenate([wm, 1e-4 * np.random.default_rng(r).normal(size=(a.B, a.C - wm.shape[1])) * np.abs(wm).mean()], 1)
    U[r], w[r] = Um, wm
tg = fastobj.Target(tol=1e-8)
def e2(U, w, exact=False):
    u = U / jnp.linalg.norm(U, axis=2, keepdims=True)
    return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u, w, tg), tg, exact), 1e-30))
def dpen(w):
    return 0.5 * jnp.sum(jnp.sum(jnp.abs(w), axis=1) ** 2 - jnp.sum(w, axis=1) ** 2)
e2x = jax.jit(lambda U, w: e2(U, w, True))
t0 = time.time()
print(f'shape ({a.R},{a.B},{a.C}) groups merged {sizes}: start e2 {1e3*float(e2x(jnp.asarray(U), jnp.asarray(w))):.3f} mHa', flush=True)
p = (jnp.asarray(U), jnp.asarray(w)); done = 0
while done < a.iters:
    p = fastfit.lbfgs(lambda q: e2(q[0], q[1]) + a.kappa * dpen(q[1]), p, 500)
    done += 500
    print(f'  {done} its: e2 {1e3*float(e2x(*p)):.3f} mHa  D {float(dpen(p[1])):.2f} ({time.time()-t0:.0f}s)', flush=True)
U, w = np.asarray(p[0]), np.asarray(p[1])
# offsets and metrics with exact (continuous) vectors
from refine import Problem, optimize_offsets, rotate_columns
from dfthcsos.scoreinfra.reference import check_fcidump, load_reference
from dfthcsos.verify import native_inputs
from dfthcsos.scoreinfra.dfthc_math import evaluate_dfthc_vectors
ref = load_reference(check_fcidump())
with np.load('google-verifiable-quantum-circuit-compilation/verifiers/dfthcsos/FeMoCo76o113e.fixed_shifts.npz') as s:
    sh = {k: np.array(s[k]) for k in ('H1_I', 'Hsym_lower')}
u = U / np.linalg.norm(U, axis=2, keepdims=True)
_, _, S, beta = native_inputs({'U': u, 'W': w, 'H2_I': w.sum(1), **sh})
W = -w.sum(1)
for k in range(2):
    w, W = rotate_columns(w, W, sweeps=1, seed=k, hops=0)
    pr = Problem(u, w, ref, S, beta); W = optimize_offsets(pr, W, 1e-6, 1000)
_, vec = np.linalg.eigh(pr.h1(W))
m = evaluate_dfthc_vectors(np.vstack([vec.T, u.reshape(-1, N)]), w, W, S, beta, ref, energy_upper=-22140.27335)
print('RESULT', json.dumps({'shape': [a.R, a.B, a.C], 'iters': a.iters, **{k: float(m[k]) for k in ('error_1', 'error_2', 'Lambda', 'E_gap', 'lambda_eff')}}), flush=True)
np.savez(a.out, U=u, W=w, H2_I=W + w.sum(1), **sh)
