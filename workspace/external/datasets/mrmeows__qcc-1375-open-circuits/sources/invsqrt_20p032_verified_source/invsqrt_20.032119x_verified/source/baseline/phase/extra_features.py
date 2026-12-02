import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import json,math
import numpy as np
import rotation_calibration as RC
p=Path(__file__).resolve().parent; D=np.load(p/'phase_data.npz'); B0=D['bits']; err=D['err']; tol=D['tol']; xs=D['xs']; lines,rots=RC.parse_kmx((p.parent/'baseline.kmx').read_text())
counted=[j for j,r in enumerate(rots) if r['counted']]
def estimate(nrot,margin,tof=1378,tbase=1):
 if margin<=0: return float('inf')
 return 78*(tof+(tbase+nrot*(.56*math.log2(nrot*2**64/(math.pi*margin))+5.3))/4)
for feature in ['constant','high_range','x21','x20']:
 if feature=='constant': featurebits=np.ones(len(B0),dtype=np.uint8)
 elif feature=='high_range': featurebits=(xs>=1048576).astype(np.uint8)
 else: featurebits=((xs>>int(feature[1:]))&1).astype(np.uint8)
 B=np.c_[B0,featurebits]
 for drop in [False,True]:
  free=counted+[46]; shift=np.zeros(len(err)); ds=np.zeros(47,dtype=np.int64)
  if drop:
   free.remove(17); ds[17]=-RC.theta_units(rots[17]['t'])[0]; shift=B[:,17].astype(float)*ds[17]
  print('FIT',feature,drop,flush=True)
  d,m=RC.fit(err,tol,B,free,shift,bound_units=2**38,start=2048,add=200,verbose=False)
  ds[free]=d
  m,iw=RC.exact_margin(err,tol,B,ds)
  est=estimate(44+(0 if drop else 1),m,tof=1378+(feature=='high_range')-(drop))
  report={'feature':feature,'drop':drop,'margin':m,'worst_x':int(xs[iw]),'estimate':est,'deltas':ds.tolist()}
  print(json.dumps({k:v for k,v in report.items() if k!='deltas'}),flush=True)
  (p/f'extra_{feature}_{int(drop)}.json').write_text(json.dumps(report,indent=2))
