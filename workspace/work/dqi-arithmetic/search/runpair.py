import sys; sys.path.insert(0,'.')
from tensors import *; from flip import search; from tower42 import tower42
secs=float(sys.argv[1]); seed=int(sys.argv[2])
def f(i,j): return gf_mul(1<<i,1<<(j%12),0x1053)<<(12*(j//12))
T=tensor_of_map(12,24,f)
t42=tower42()
S0=[(a,b,c) for a,b,c in t42]+[(a,b<<12,c<<12) for a,b,c in t42]
verify=lambda S:eval_terms(S,12,24)==T
assert verify(S0)
best=search(S0,verify,69,secs,seed)
print('FINAL',len(best))
if len(best)<84: print(best)
