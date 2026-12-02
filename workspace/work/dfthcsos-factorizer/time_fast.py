import sys, time, numpy as np
sys.path.insert(0, 'work/dfthcsos-factorizer'); sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import jax; jax.config.update('jax_enable_x64', True); jax.config.update('jax_default_matmul_precision','highest')
import jax.numpy as jnp
import fastobj, encode, quantize
z = np.load(sys.argv[1]); U, w = z['U'], jnp.asarray(z['W']); R,B,N = U.shape
edges = encode.log_depth_tree(N)
th = jnp.asarray(encode.signed_angles(U.reshape(-1,N), edges))
for tol in [None, 1e-9, 1e-8, 1e-7]:
    tg = fastobj.Target(tol=tol)
    def cost(th, w, exact):
        u = quantize.decode(th, edges, N).reshape(R,B,N)
        return jnp.sqrt(jnp.maximum(fastobj.e2sq(fastobj.At_of(u, w, tg), tg, exact), 0))
    vg = jax.jit(jax.value_and_grad(lambda a,b: cost(a,b,tol is None), argnums=(0,1)))
    v,g = vg(th,w); ex = jax.jit(lambda a,b: cost(a,b,True))(th,w)
    t=time.time()
    for _ in range(5): v,g = vg(th,w); g[0].block_until_ready()
    print(tol, 'e2 %.6f mHa exact %.6f  %.3f s' % (1e3*float(v), 1e3*float(ex), (time.time()-t)/5), flush=True)
