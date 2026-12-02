import sys, time, numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
from paths import FCIDUMP, SHIFTS, UPPER_ENERGY
import jax; jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision','highest')
import jax.numpy as jnp
from dfthc import df_thc_sga; df_thc_sga.dtype = jnp.float64
from dfthc.train_df_thc_sga import Initialize
import encode, quantize
ref = Initialize(str(FCIDUMP), UPPER_ENERGY)
ref = {k: (jnp.asarray(v, jnp.float64) if hasattr(v, 'dtype') and jnp.issubdtype(v.dtype, jnp.floating) else v) for k, v in ref.items()}
with np.load(SHIFTS) as z: fs = {k: jnp.asarray(z[k], jnp.float64) for k in ('Hsym_lower','H1_I')}
z = np.load(sys.argv[1]); U, w = z['U'], z['W']; R,B,N = U.shape
edges = encode.log_depth_tree(N)
th = jnp.asarray(encode.signed_angles(U.reshape(-1,N), edges))
m = np.where(np.asarray(ref['tril'][0]) == np.asarray(ref['tril'][1]), 1.0, 2.0); smm = jnp.asarray(np.sqrt(np.outer(m,m)))
def cost(th, w):
    u = quantize.decode(th, edges, N).reshape(R,B,N)
    r = smm * df_thc_sga.Compute_H2_residual_after_symmetry_shift(fs, ref, df_thc_sga.Compute_H2_sqrt(u, w))
    return jnp.sqrt(jnp.sum(r**2))
vg = jax.jit(jax.value_and_grad(cost, argnums=(0,1)))
v,_ = vg(th, jnp.asarray(w)); print('error_2 %.4f mHa' % (1e3*float(v)))
t=time.time()
for _ in range(5): v,g = vg(th, jnp.asarray(w)); g[0].block_until_ready()
print('%.3f s per value+grad' % ((time.time()-t)/5))
