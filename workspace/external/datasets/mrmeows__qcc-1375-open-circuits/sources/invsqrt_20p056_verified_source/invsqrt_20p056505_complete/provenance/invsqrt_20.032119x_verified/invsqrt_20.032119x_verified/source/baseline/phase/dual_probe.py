import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import rotation_calibration as RC
p=Path(__file__).resolve().parent;D=np.load(p/'phase_data.npz');B=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs'];lines,rots=RC.parse_kmx((p.parent/'baseline.kmx').read_text())
free=[j for j,r in enumerate(rots) if r['counted']];slack=tol.astype(np.int64)-np.abs(err);ii=np.argsort(slack)[:8192];S=2**28;bf=B[ii][:,free].astype(float);A=np.vstack([np.c_[bf,np.ones(len(ii))],np.c_[-bf,np.ones(len(ii))]]);rhs=np.r_[tol[ii]-err[ii],tol[ii]+err[ii]]/S
# Avoid uint64/int64 mixed float issue: computed above is float because mixed.
r=linprog(np.r_[np.zeros(len(free)),-1.],A_ub=A,b_ub=rhs,bounds=[(-1024,1024)]*len(free)+[(None,None)],method='highs')
print(r.success,r.x[-1]*S); w=r.ineqlin.marginals[:len(ii)]-r.ineqlin.marginals[len(ii):]; sel=np.flatnonzero(np.abs(w)>1e-9)
print('dual support',len(sel));
for k in sel: print(int(xs[ii[k]]),float(w[k]))
for k in range(22): print('bit sensitivity',k,float((((xs[ii]>>k)&1)*w).sum()))
np.savez(p/'dual.npz',xs=xs[ii[sel]],weights=w[sel])
