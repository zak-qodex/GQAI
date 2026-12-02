"""Price of graded don't-cares when the fills are fixed BEFORE a refit (as inside progressive rounding).
Case R: words with free bits fixed at their rounded values, all other angles + w refit continuously.
Case F: same words fixed at random fills of their free low bits, same refit. price = e2_F^2 - e2_R^2.
    expA_refit.py TAU[,TAU..] ITERS
"""
import sys, time
sys.path.insert(0, 'work/dfthcsos-codesign'); sys.path.insert(0, 'work/dfthcsos-factorizer')
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import numpy as np
import jax
jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision', 'highest')
import jax.numpy as jnp
import fastobj, quantize, fastfit, dc

z = np.load('work/dfthcsos-factorizer/heliosli_live/submission.npz')
Wd = z['angle_words'].astype(np.int64); E = np.asarray(z['tree_edges']); brot = 8
w0 = jnp.asarray(z['W'], jnp.float64); R, B, C = w0.shape; N = 76
tg = fastobj.Target()
def signed(x): return ((x + 64) % 256) - 64
th0 = signed(Wd[N:]) / 128.0
m, _ = dc.mags(Wd, E, brot); m = m[N:]
def e2(th, w):
    u = quantize.decode(th, E, N).reshape(R, B, N)
    return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u, w, tg), tg, True), 1e-30))
e2j = jax.jit(e2)
print('live e2 (fastobj)', 1e3 * float(e2j(jnp.asarray(th0), w0)), flush=True)
iters = int(sys.argv[2])
def refit(fixmask, fixval):
    fm = jnp.asarray(fixmask, jnp.float64); fv = jnp.asarray(fixval)
    f = lambda p: e2(fm * fv + (1 - fm) * p[0], p[1])
    th, w = fastfit.lbfgs(f, (jnp.asarray(th0), w0), iters)
    return 1e3 * float(e2j(fm * fv + (1 - fm) * th, w))
t0 = time.time()
none = refit(np.zeros(th0.shape, bool), th0)
print(f'reference: nothing fixed, refit {iters}: e2 {none:.4f} ({time.time()-t0:.0f}s)', flush=True)
for tau in [float(x) for x in sys.argv[1].split(',')]:
    d = dc.free_bits(m, tau)
    fix = d > 0
    rng = np.random.default_rng(0)
    low = Wd[N:] & 127; mask = (1 << d) - 1
    new7 = (low & ~mask) | (rng.integers(0, 128, low.shape) & mask)
    thf = signed(new7 | ((new7 >> 6) & 1) << 7) / 128.0
    eR = refit(fix, th0); eF = refit(fix, thf)
    print(f'tau {tau:g}: words with free bits {fix.mean():.3f}, free-bit frac {d.sum()/(7*d.size):.3f}; '
          f'e2 R {eR:.4f} F {eF:.4f} mHa; price {eF**2 - eR**2:.2f} mHa^2 ({time.time()-t0:.0f}s)', flush=True)
