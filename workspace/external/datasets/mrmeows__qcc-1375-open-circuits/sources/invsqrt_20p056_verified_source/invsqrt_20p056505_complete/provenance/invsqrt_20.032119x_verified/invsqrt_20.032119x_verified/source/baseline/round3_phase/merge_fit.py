"""Fit a genuinely single summed phase word, before building its arithmetic."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,time,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'phase'))
import rotation_calibration as R
D=np.load(ROOT/'phase/phase_data.npz');B=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs']
lines,rots=R.parse_kmx((ROOT/'baseline.kmx').read_text())
ideal=np.array([1<<(46+j) for j in range(17)]+[1<<(28+j) for j in range(29)],dtype=np.int64)
original=np.array([R.theta_units(r['t'])[0] for r in rots],dtype=np.int64)
e=err+B.astype(np.int64)@(ideal-original)
word=np.zeros(len(B),dtype=np.uint64)
for j in range(17):word+=B[:,j].astype(np.uint64)<<(18+j)
for j in range(29):word+=B[:,17+j].astype(np.uint64)<<j
M=((word[:,None]>>np.arange(36,dtype=np.uint64))&1).astype(np.uint8)
print('merged word width',int(word.max()).bit_length(),'raw error ratio',float(np.max(np.abs(e)/tol)),flush=True)
np.savez(ROOT/'round3_phase/merged_features.npz',bits=M,err=e,tol=tol,xs=xs)
for free in [list(range(33)),list(range(1,33))]:
 print('fit',len(free),'fine rotations',flush=True)
 fixed_shift = -M[:,0].astype(np.int64)*(1<<28) if 0 not in free else np.zeros(len(e))
 d,m=R.fit(e,tol,M,free,fixed_shift,bound_units=2**40,start=8192,add=500,verbose=True)
 ds=np.zeros(36,dtype=np.int64);ds[free]=d
 if 0 not in free:ds[0]=-(1<<28)
 margin,ix=R.exact_margin(e,tol,M,ds)
 report={'fine_count':len(free),'margin':margin,'worst_x':int(xs[ix]),'deltas':ds.tolist(),'fine_indices':free}
 print(report,flush=True)
 (ROOT/f'round3_phase/merged_fit_{len(free)}.json').write_text(json.dumps(report,indent=2))
 if margin<=0:break
