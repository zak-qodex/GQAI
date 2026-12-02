"""Refit (w, W) at fixed ALL words (two-body and one-body rows), so the public loaders stay byte for byte.

Augmented Lagrangian on log lambda_eff with constraints e2 <= T2, e1 <= T1 (one-body rows fixed, exact
eigenvalues matched as the verifier does), E_gap >= floor + margin. Then exact column gauges (refine.py
rotate_columns) which keep e1, e2, E_gap and lower Lambda's L1 term. Own code; uses marculera's
refit_weights.WeightProblem / error_terms (Apache-2.0).

    fixedword_refit.py IN.npz OUT.npz [--t2 19.99999] [--t1 19.9] [--margin 2e-7]
"""
import argparse, json, sys, time
import numpy as np
from scipy.optimize import minimize, linear_sum_assignment
sys.path.insert(0, 'work/dfthcsos-factorizer/dfthc_refit')
import refit_weights as rw
from refine import rotate_columns, official, GAP_FLOOR

ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out')
ap.add_argument('--t2', type=float, default=19.99999); ap.add_argument('--t1', type=float, default=19.9)
ap.add_argument('--margin', type=float, default=2e-7); ap.add_argument('--outer', type=int, default=15)
ap.add_argument('--inner', type=int, default=300); ap.add_argument('--freeze-w', action='store_true')
a = ap.parse_args()
z = np.load(a.inp); data = {k: np.array(z[k]) for k in z.files}
brot = int(data['brot']) if 'brot' in data else 8
edges = data['tree_edges'].astype(np.int64); N = 76
w0 = data['W'].astype(float); W0 = data['H2_I'].astype(float) - w0.sum(1); R, B, C = w0.shape
words = data['angle_words'].astype(np.int64)
u = rw.encode.decode(words[N:], edges, brot).reshape(R, B, N); u /= np.linalg.norm(u, axis=2, keepdims=True)
V = rw.encode.decode(words[:N], edges, brot); V /= np.linalg.norm(V, axis=1, keepdims=True)
ref = rw.load_reference(rw.check_fcidump())
with np.load(rw.SHIFTS) as s:
    _, _, S, beta = rw.native_inputs({'U': u, 'W': w0, 'H2_I': data['H2_I'], 'H1_I': s['H1_I'], 'Hsym_lower': s['Hsym_lower']})
K, Q, T2 = rw.error_terms(u, np.asarray(ref['tei'], float), S)
eta = int(ref['electrons'])
base = ref['h1_thc'] - 0.5 * eta * S + beta * np.eye(N)
wp = rw.WeightProblem(u, K, Q, T2, base, float(rw.UPPER_ENERGY - ref['ecore'] + eta * beta))
start = official(data, brot); print('start', json.dumps(start), flush=True)

def e1_and_grad(w, W):
    k = np.einsum('rc,rbc->rb', W, w)
    h1p = base - np.einsum('rb,rbp,rbq->pq', k, u, u, optimize=True)
    lam, E = np.linalg.eigh(h1p)
    ov = np.abs(V @ E); ri, ci = linear_sum_assignment(-ov)
    ml = np.empty(N); ml[ri] = lam[ci]
    M = (V.T * ml) @ V - h1p
    e1 = np.linalg.norm(M)
    # d(e1^2)/dh1' = 2 [ sum_j (v_j^T M v_j) e_{m(j)} e_{m(j)}^T - M ]
    coef = np.einsum('jp,pq,jq->j', V, M, V)
    Em = E[:, ci]                          # eigenvector matched to row ri
    G = 2 * ((Em * coef[ri]) @ Em.T - M)
    dk = -np.einsum('rbp,pq,rbq->rb', u, G, u, optimize=True) / (2 * e1)   # d e1 / dk
    return e1, np.einsum('rb,rc->rbc', dk, W), np.einsum('rb,rbc->rc', dk, w)

t1, t2, floor = 1e-3 * a.t1, 1e-3 * a.t2, GAP_FLOOR + a.margin
sc = np.concatenate([np.full(w0.size, np.std(w0)), np.full(W0.size, np.std(W0))])
y = np.zeros(3); rho = 1.0
def unpack(zz):
    x = zz * sc; return x[:w0.size].reshape(w0.shape), x[w0.size:].reshape(W0.shape)
def lag(zz):
    w, W = unpack(zz)
    if a.freeze_w: w = w0
    (e2, gap, Lam), (de2, dgap, dLam) = wp.evaluate(w, W)
    e1, de1w, de1W = e1_and_grad(w, W)
    rad = gap * (2 * Lam - gap)
    if rad <= 0: return 1e12, np.zeros_like(zz)
    f = 500 * np.log(rad)
    gw, gW = [1e3 * ((Lam - gap) * g + gap * l) / rad for g, l in zip(dgap, dLam)]
    cons = [(1e3 * (e2 - t2), (de2, 0 * W)), (1e3 * (e1 - t1), (de1w, de1W)), (1e3 * (floor - gap), (-dgap[0], -dgap[1]))]
    for i, (cv, (gcw, gcW)) in enumerate(cons):
        p = max(0.0, y[i] + rho * cv)
        f += (p ** 2 - y[i] ** 2) / (2 * rho)
        gw = gw + 1e3 * p * gcw; gW = gW + 1e3 * p * gcW
    if a.freeze_w: gw = 0 * gw
    return f, np.concatenate([gw.ravel(), gW.ravel()]) * sc
zz = np.concatenate([w0.ravel(), W0.ravel()]) / sc
best = None; t0 = time.time()
for it in range(a.outer):
    res = minimize(lag, zz, jac=True, method='L-BFGS-B', options={'maxiter': a.inner, 'maxcor': 30, 'ftol': 1e-14, 'gtol': 1e-8, 'maxls': 40})
    zz = res.x; w, W = unpack(zz)
    if a.freeze_w: w = w0
    (e2, gap, Lam), _ = wp.evaluate(w, W); e1 = e1_and_grad(w, W)[0]
    cv = np.array([1e3 * (e2 - t2), 1e3 * (e1 - t1), 1e3 * (floor - gap)])
    lamf = float(np.sqrt(gap * (2 * Lam - gap)))
    print(f'outer {it}: e2 {1e3*e2:.6f} e1 {1e3*e1:.3f} gap {gap:.7f} Lambda {Lam:.4f} lambda_eff {lamf:.6f} ({time.time()-t0:.0f}s)', flush=True)
    if (cv <= 0).all() and (best is None or lamf < best[0]): best = (lamf, w.copy(), W.copy())
    y = np.maximum(0, y + rho * cv)
    if cv.max() > 1e-4: rho = min(rho * 2, 1000)
if best is None: print('no feasible point'); sys.exit(1)
_, w, W = best
out = None
for k in range(3):
    w2, W2 = rotate_columns(w, W, sweeps=2, seed=k)
    cand = dict(data); cand['W'] = w2; cand['H2_I'] = W2 + w2.sum(1)
    m = official(cand, brot); print('gauge', k, json.dumps(m), flush=True)
    ok = m['error_2'] <= 0.02 and m['error_1'] <= 0.02 and m['E_gap'] > GAP_FLOOR and m['Lambda'] > 49
    if ok and (out is None or m['lambda_eff'] < out[0]): out = (m['lambda_eff'], cand)
    w, W = w2, W2
cand0 = dict(data); cand0['W'] = best[1]; cand0['H2_I'] = best[2] + best[1].sum(1); m0 = official(cand0, brot)
print('no-gauge', json.dumps(m0))
if out is None or m0['lambda_eff'] < out[0]: out = (m0['lambda_eff'], cand0)
np.savez(a.out, **out[1]); print('RESULT lambda_eff', out[0], 'start', start['lambda_eff']); print('saved', a.out)
