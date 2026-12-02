"""Price of coding delta bit-plane b on the words of circuits KS: per-block affine codes; refit the
other angles + w with the coded words fixed (F) vs the same words fixed at their live values (R).
One-body rows: protected unless --onebody (then e1 measured raw with the verifier).
    expC.py B KS(comma) ITERS
"""
import sys, time
sys.path.insert(0, 'work/dfthcsos-codesign'); sys.path.insert(0, 'work/dfthcsos-factorizer')
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import numpy as np
import jax
jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, quantize, fastfit, dc
from code_plane import code_plane, check_rank, signed
from dfthcsos.verify import load_inputs, evaluate_words

z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
Wd = z['angle_words'].astype(np.int64); E = np.asarray(z['tree_edges']); brot = 8
w0 = jnp.asarray(z['W'], jnp.float64); R, B, C = w0.shape; N = 76
b = int(sys.argv[1]); ks = [int(k) for k in sys.argv[2].split(',')]; iters = int(sys.argv[3])
T = [t for k in ks for t in range(5 * k, 5 * k + 5)]
m, _ = dc.mags(Wd, E, brot)
rw = np.ones(Wd.shape[0]); rw[N:] = np.linalg.norm(np.asarray(z['W']).reshape(R * B, C), axis=1)
weight = (m ** 2) * (rw[:, None] ** 2)
Wc, moved = code_plane(Wd, T, b, weight, protect_onebody=1e6)
print(f'bit {b} circuits {ks}: rows moved {moved} of {len(T)*Wd.shape[0]} ({moved/(len(T)*Wd.shape[0]):.3f}); '
      f'one-body words moved {(Wc[:N] != Wd[:N]).sum()}; ranks after {check_rank(Wc, T, b)[:10]}', flush=True)
inp = load_inputs({k: z[k] for k in ('U', 'W', 'H2_I', 'H1_I', 'Hsym_lower')})
r0 = evaluate_words(inp, Wd, E, brot); r1 = evaluate_words(inp, Wc, E, brot)
print('raw verifier e1/e2 live', round(1e3*r0['error_1'], 3), round(1e3*r0['error_2'], 3), ' coded (no refit)',
      round(1e3*r1['error_1'], 3), round(1e3*r1['error_2'], 3), flush=True)
tg = fastobj.Target()
def e2(th, w):
    u = quantize.decode(th, E, N).reshape(R, B, N)
    return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u, w, tg), tg, True), 1e-30))
e2j = jax.jit(e2)
th0 = signed(Wd[N:]) / 128.0; thc = signed(Wc[N:]) / 128.0
fix = np.zeros(th0.shape, bool); fix[:, T] = True
def refit(fixval):
    fm = jnp.asarray(fix, jnp.float64); fv = jnp.asarray(fixval)
    th, w = fastfit.lbfgs(lambda p: e2(fm * fv + (1 - fm) * p[0], p[1]), (jnp.asarray(th0), w0), iters)
    return 1e3 * float(e2j(fm * fv + (1 - fm) * th, w))
t0 = time.time()
eR = refit(th0); eF = refit(thc)
print(f'refit {iters}: e2 R {eR:.4f} F {eF:.4f}  price {eF**2 - eR**2:.2f} mHa^2 ({time.time()-t0:.0f}s)', flush=True)
