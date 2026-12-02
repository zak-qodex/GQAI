import sys; sys.path.insert(0,'.')
from tensors import *; from flip import search; from tower42 import tower42
secs=float(sys.argv[1]); seed=int(sys.argv[2])
T=tensor_of_map(12,12,lambda i,j:gf_mul(1<<i,1<<j,0x1053))
S0=tower42(); verify=lambda S:eval_terms(S,12,12)==T
assert verify(S0)
best=search(S0,verify,41,secs,seed,plateau=int(sys.argv[3]) if len(sys.argv)>3 else 300000)
print('FINAL',len(best)); 
if len(best)<42: print(best)
