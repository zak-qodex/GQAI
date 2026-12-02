import sys, os; sys.path[:0]=['.','../gadgets']
from tensors import eval_terms; from flip import search
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from formulas import mulE_terms, e_mul
    S0=list(mulE_terms())
secs=float(sys.argv[1]); seed=int(sys.argv[2])
T=[[e_mul(1<<i,1<<j) for j in range(24)] for i in range(24)]
verify=lambda S: eval_terms(S,24,24)==T
assert verify(S0)
best=search(S0,verify,98,secs,seed)
print('FINAL',len(best))
if len(best)<99: print(best)
