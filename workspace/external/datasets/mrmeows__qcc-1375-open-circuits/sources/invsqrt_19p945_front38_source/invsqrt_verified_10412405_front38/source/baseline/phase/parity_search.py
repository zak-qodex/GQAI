import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import math,json
import numpy as np
import rotation_calibration as RC
p=Path(__file__).resolve().parent;D=np.load(p/'phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs'];lines,rots=RC.parse_kmx((p.parent/'baseline.kmx').read_text());free0=[j for j,r in enumerate(rots) if r['counted']]
dual=np.load(p/'dual.npz'); W=np.zeros(2**22); W[dual['xs'].astype(int)]=dual['weights']; step=1
while step<len(W):
 v=W.reshape(-1,2,step);a=v[:,0,:].copy(); b=v[:,1,:].copy();v[:,0,:]=a+b;v[:,1,:]=a-b;step*=2
best=np.argsort(np.abs(W))[-5:][::-1]
print('parity masks',[(int(i),float(W[i])) for i in best],flush=True)
def estimate(nrot,m,drop):
 if m<=0:return float('inf')
 return 78*(1378-int(drop)+(1+nrot*(.56*math.log2(nrot*2**64/(math.pi*m))+5.3))/4)
for mask in [1<<11,1<<12,1<<14]+best[:2].tolist():
 featurebits=(np.bitwise_count(xs & mask)&1).astype(np.uint8); B=np.c_[B0,featurebits]
 for drop in [False,True]:
  free=free0+[46];shift=np.zeros(len(err));ds=np.zeros(47,dtype=np.int64)
  if drop: free.remove(17);ds[17]=-RC.theta_units(rots[17]['t'])[0];shift=B[:,17].astype(float)*ds[17]
  print('FIT',mask,drop,flush=True)
  d,m=RC.fit(err,tol,B,free,shift,bound_units=2**38,start=2048,add=200,verbose=False);ds[free]=d;m,iw=RC.exact_margin(err,tol,B,ds)
  est=estimate(44+(not drop),m,drop);report=dict(mask=int(mask),drop=drop,margin=m,worst_x=int(xs[iw]),estimate=est,deltas=ds.tolist())
  print(json.dumps({k:v for k,v in report.items() if k!='deltas'}),flush=True);(p/f'parity_{mask}_{int(drop)}.json').write_text(json.dumps(report,indent=2))
