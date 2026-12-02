import sys, numpy as np
from dfthcsos.verify import load_inputs, evaluate_words
from dfthcsos.scoreinfra.dfthc_math import *
path = sys.argv[1]
z = np.load(path)
print({k: z[k].shape for k in z.files})
inp = load_inputs(path)
w, W = inp.w, inp.W
print("w shape", w.shape, "W range", W.min(), W.max())
words = z['angle_words']; edges = z['tree_edges']
brot = int(sys.argv[2]) if len(sys.argv)>2 else 8
m = evaluate_words(inp, words, edges, brot); print(m)
u_all = reconstruct_u_vectors(words/(1<<(brot-1)), edges)
ob, ub = split_u_vectors(u_all, w)
X = reconstruct_x(ub, w); X = np.tril(X)+np.swapaxes(np.tril(X,-1),-1,-2)
ref = inp.ref
h1 = ref['oei'] - 0.5*np.einsum('prrq->pq', ref['tei'])
h1p = build_h1_prime(h1, inp.S, inp.beta_1, ref['electrons'], W, X)
ev = np.linalg.eigvalsh(h1p)
print("lambda_h1 =", np.abs(ev).sum(), " neg sum", ev[ev<0].sum(), " npos", (ev>0).sum())
print("lambda_h2 =", lambda_h2(w, W))
wB = W + w.sum(1)
print("sum W^2/2 =", 0.5*(W**2).sum(), " ecore", ref['ecore'], " eta*beta1", ref['electrons']*inp.beta_1)
l1 = np.abs(w).sum(1)
print("per-(rho) lambda2:", (0.25*(l1+np.abs(wB))**2).sum(1))
print("zero-angle fraction (2-body):", (words[76:]==0).mean(), " one-body:", (words[:76]==0).mean())
nz = (words[76:]!=0).sum(1); print("nonzero angles per 2-body row: mean", nz.mean(), "min", nz.min(), "max", nz.max())
