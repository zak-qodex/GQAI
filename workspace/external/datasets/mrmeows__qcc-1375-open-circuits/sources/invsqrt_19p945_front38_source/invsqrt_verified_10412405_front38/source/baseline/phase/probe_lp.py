import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import numpy as np
from scipy.linalg import svd
import rotation_calibration as RC
p=Path(__file__).resolve().parent; D=np.load(p/'phase_data.npz'); B=D['bits']; err=D['err']; tol=D['tol']; lines,rots=RC.parse_kmx((p.parent/'baseline.kmx').read_text())
ii=np.unique(np.r_[np.arange(65536),np.linspace(65536,len(B)-1,65536,dtype=int)])
G=B[ii].astype(float); u,s,v=svd(G,full_matrices=False); print('singular values',s,flush=True)
report=dict(num_qubits=78,toffoli_count=1378,t_count=1,score=132372.74)
def rot(eps): return .56*np.log2(1/eps)+5.3
results=RC.search(err,tol,B,rots,report,rot,max_drop=2)
for r in results:
 if r['fitted'] and r['margin']>0:
  path=p/('calibrate_drop'+str(r['drop'])+'.kmx')
  path.write_text(RC.rewrite(lines,rots,{j:int(d) for j,d in enumerate(r['deltas'])},r['dropped']))
  print(path,r['estimate'],flush=True)
