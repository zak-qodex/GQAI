import sys, numpy as np, time
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
from paths import FCIDUMP, SHIFTS, UPPER_ENERGY
import jax; jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
from dfthc import df_thc_sga; df_thc_sga.dtype = jnp.float64
from dfthc.train_df_thc_sga import Initialize
ref = Initialize(str(FCIDUMP), UPPER_ENERGY)
ref = {k: (jnp.asarray(v, jnp.float64) if hasattr(v, 'dtype') and jnp.issubdtype(v.dtype, jnp.floating) else v) for k, v in ref.items()}
with np.load(SHIFTS) as z: fs = {k: jnp.asarray(z[k], jnp.float64) for k in ('Hsym_lower','H1_I')}
N=76
T = -np.asarray(df_thc_sga.Compute_H2_residual_after_symmetry_shift(fs, ref, jnp.zeros((1,1,N,N))))
i, j = (np.asarray(t) for t in ref['tril']); m = np.where(i == j, 1.0, 2.0); d = np.sqrt(m)
Tt = d[:,None]*T*d[None,:]
print('sym err', abs(Tt-Tt.T).max())
t=time.time(); lam, V = np.linalg.eigh(0.5*(Tt+Tt.T)); print('eig %.1fs'%(time.time()-t))
a=np.abs(lam); print('max', a.max(), 'neg sum', lam[lam<0].sum(), 'n neg > 1e-6', (lam< -1e-6).sum())
for tol in [1e-4,1e-5,1e-6,1e-7,1e-8]:
    k=a>tol; print(tol, k.sum(), 'dropped frob %.3e'%np.sqrt((lam[~k]**2).sum()))
np.savez('work/dfthcsos-factorizer/target_eig.npz', lam=lam, V=V, i=i, j=j, d=d, normT2=(Tt**2).sum())
