import os, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
WORK=HERE.parent
sys.path.insert(0,str(WORK/'official'))
sys.path.insert(0,str(WORK/'official'/'kickmix'))
import kickmix as km
from invsqrt import verify_submission_invsqrt as IV
import rotation_calibration as RC
text=(WORK/'baseline.kmx').read_text()
lines,rots=RC.parse_kmx(text)
print('rotation count',len(rots),'synth',sum(r['counted'] for r in rots),flush=True)
t=time.monotonic()
xs,err,tol,bits,Q=RC.collect(km,IV,IV.ProblemSpecInvSqrt.for_n_p(10),text,rots,batch=16384)
np.savez(HERE/'phase_data.npz',xs=xs,err=err,tol=tol,bits=bits,Q=Q)
print('DONE seconds',time.monotonic()-t,'ratio',np.max(np.abs(err)/tol),'minmargin',np.min(tol.astype(np.int64)-np.abs(err)),flush=True)
