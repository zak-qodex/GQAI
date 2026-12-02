from pathlib import Path
import numpy as np
import rotation_calibration as RC
p=Path(__file__).resolve().parent
D=np.load(p/'phase_data.npz'); B=D['bits']; xs=D['xs']; err=D['err']; tol=D['tol']; lines,rots=RC.parse_kmx((p.parent/'baseline.kmx').read_text())
for j,r in enumerate(rots):
 inds=np.flatnonzero(B[:,j]); print(j,r['line']+1,float(r['t']),len(inds),'support minmax',xs[inds[0]] if len(inds) else '-',xs[inds[-1]] if len(inds) else '-')
 for k in range(j):
  if np.array_equal(B[:,j],B[:,k]): print('DUPLICATE',k,j)
slack=tol.astype(np.int64)-np.abs(err)
for i in np.argsort(slack)[:20]: print('binding',xs[i],err[i],tol[i],slack[i])
