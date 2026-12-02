"""Fast exact error_2 for DF-THC in packed, multiplicity-weighted pair space (own code).

e2^2 = || D (A^T A - T) D ||_F^2 with A[(r,c),p] = sum_b w[r,b,c] u_rb[i_p] u_rb[j_p], D = diag(sqrt m)
     = ||At At^T||^2 - 2 tr(At Tt At^T) + ||Tt||^2,   At = A D, Tt = D T D (2926 x 2926).
The (351 x 351) Gram replaces the (2926 x 2926) one. With rank=k, Tt is replaced by its top-|lambda|
eigenpairs (for speed); `exact` always uses the dense Tt.
"""
import numpy as np
import jax, jax.numpy as jnp

class Target:
    def __init__(self, path='work/dfthcsos-factorizer/target_eig.npz', tol=None):
        z = np.load(path)
        lam, V = z['lam'], z['V']
        self.i, self.j, self.d = z['i'], z['j'], z['d']
        self.normT2 = float(z['normT2'])
        self.Tt = jnp.asarray((V * lam) @ V.T)
        if tol is not None:
            k = np.abs(lam) > tol
            self.lam = jnp.asarray(lam[k]); self.V = jnp.asarray(V[:, k])
            self.drop = float((lam[~k] ** 2).sum())
        else:
            self.lam = None

def At_of(u, w, tg):
    """u (R,B,N) unit rows, w (R,B,C) -> At (R*C, P)."""
    pairs = u[:, :, tg.i] * u[:, :, tg.j] * tg.d[None, None, :]
    R, B, C = w.shape
    return jnp.einsum('rbc,rbp->rcp', w, pairs).reshape(R * C, -1)

def e2sq(At, tg, exact=True):
    G = At @ At.T
    if exact or tg.lam is None:
        cross = jnp.sum((At @ tg.Tt) * At)
    else:
        Y = At @ tg.V
        cross = jnp.sum(tg.lam * jnp.sum(Y * Y, axis=0))
    return jnp.sum(G * G) - 2.0 * cross + tg.normT2
