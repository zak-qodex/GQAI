import sys; sys.path.insert(0,'.')
from tensors import gf_mul; from quadflip import *
which=sys.argv[1]; secs=float(sys.argv[2]); seed=int(sys.argv[3])
if which=='gf8': n,mod=3,0xB
elif which=='gf16': n,mod=4,0x13
elif which=='gf32': n,mod=5,0x25
elif which=='gf64': n,mod=6,0x43
elif which=='gf4096': n,mod=12,0x1053
target={}
for i in range(n):
    for j in range(n):
        target[(i,n+j)]=gf_mul(1<<i,1<<j,mod)
target={k:v for k,v in target.items() if v}
verify=lambda S: wedge_tensor(S,2*n)==target
if which=='gf4096':
    from tower42 import tower42; S0=[(a,b<<12,c) for a,b,c in tower42()]
else:
    S0=[(1<<i,1<<(n+j),v) for (i,jj),v in target.items() for j in [jj-n]]
assert verify(S0)
print(which,'start',len(S0))
best=search(S0,verify,int(sys.argv[4]),secs,seed)
print('FINAL',len(best),best if len(best)<60 else '')
