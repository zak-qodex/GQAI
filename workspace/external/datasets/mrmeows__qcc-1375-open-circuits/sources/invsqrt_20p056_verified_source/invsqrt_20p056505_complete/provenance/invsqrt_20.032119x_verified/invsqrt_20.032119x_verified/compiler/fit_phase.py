"""Fit phase rotations to extracted Boolean features with all-domain constraint generation.
This is numeric synthesis only, not official verification.
"""
import argparse,json,math,time
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parent
S=2.**-40
N=3133452

def initialize():
 meta=json.loads((ROOT/'phase_features.json').read_text())
 if (ROOT/'phase_features.npy').exists():F=np.load(ROOT/'phase_features.npy',mmap_mode='r')
 else:
  cache=np.load(ROOT/'phase_features_packed.npz');F=np.unpackbits(cache['packed'],axis=0,bitorder='little')[:int(cache['n'])]
 fixed=np.load(ROOT/'fixed_phase.npy')
 old=np.array([float(Fraction(v)) for v in meta['angles_turns']])
 if not (ROOT/'base_error_scaled.npy').exists():
  phase=np.asarray(fixed*2.**64,dtype=np.uint64)
  for j,a in enumerate(meta['angles_turns']):
   v=Fraction(a)*(1<<64);assert v.denominator==1
   phase+=F[:,j].astype(np.uint64)*np.uint64(int(v))
  vals=[math.isqrt((1<<130)//x) for x in range(1,N+1)]
  target=np.array([((r+1)>>1)&((1<<64)-1) for r in vals],dtype=np.uint64)
  tol=np.array([r>>25 for r in vals],dtype=np.uint64)
  err=(phase-target).view(np.int64)
  E=err.astype(np.float64)/2.**24;T=tol.astype(np.float64)/2.**24
  np.save(ROOT/'base_error_scaled.npy',E);np.save(ROOT/'tol_scaled.npy',T)
 else:E=np.load(ROOT/'base_error_scaled.npy');T=np.load(ROOT/'tol_scaled.npy')
 m=T-np.abs(E);i=int(np.argmin(m));i2=int(np.argmax(np.abs(E)/T))
 print('BASE',{'min_margin':float(m[i]*S),'min_margin_x':i+1,'worst_ratio':float(np.abs(E[i2])/T[i2]),'worst_x':i2+1},flush=True)
 return F,old,E,T,meta

def mv(F,v):
 out=np.empty(len(F))
 for start in range(0,len(F),200000):out[start:start+200000]=F[start:start+200000]@v
 return out

def run(remove=(),steps=35):
 F,old,E,T,meta=initialize();rng=np.random.default_rng(420264)
 delta=np.zeros(44);idx=np.unique(np.r_[np.arange(8192),rng.integers(0,N,10000),np.argsort(T-np.abs(E))[:1000]])
 bounds=[(-200000,200000)]*44+[(None,None)]
 for j in remove:bounds[j]=(-old[j]/S,-old[j]/S)
 records=[];started=time.monotonic()
 for it in range(steps):
  A=F[idx].astype(np.float64);ones=np.ones((len(idx),1));AA=np.r_[np.c_[A,ones],np.c_[-A,ones]]
  bb=np.r_[T[idx]-E[idx],T[idx]+E[idx]]
  obj=np.r_[np.zeros(44),-1.]
  sol=linprog(obj,A_ub=AA,b_ub=bb,bounds=bounds,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  if not sol.success:
   print('LP_FAILURE',sol.message,flush=True);break
  delta=sol.x[:44];errs=E+mv(F,delta);margins=T-np.abs(errs)
  wi=int(np.argmin(margins));minimum=float(margins[wi]);m=float(sol.x[-1])
  wr=float(np.max(np.abs(errs)/T));nr=44-len(remove)
  eps=math.pi*minimum*S/nr if minimum>0 else 0
  synth=nr*(.56*math.log2(1/eps)+5.3)/4 if eps>0 else None
  row={'iter':it,'constraints':len(idx),'lp_margin_scaled':m,'actual_margin_scaled':minimum,'worst_margin_x':wi+1,'worst_ratio':wr,'rotations':nr,'synth_C':synth,'seconds':time.monotonic()-started}
  records.append(row);print(json.dumps(row),flush=True)
  if m-minimum<2e-7:break
  worst=np.argpartition(margins,min(2000,N-1))[:2000]
  # Include all violations when few, otherwise the worst 2000 plus stratified samples.
  idx=np.unique(np.r_[idx,worst])
 out={'removed':list(remove),'scale':S,'deltas_scaled':delta.tolist(),'angles_turns_float':(old+delta*S).tolist(),'history':records,'scope':'numeric only; every legal x scanned each iteration, phase functions extracted with HMR outcomes zero'}
 name='fit_'+('_'.join(map(str,remove)) if remove else 'all')
 (ROOT/(name+'.json')).write_text(json.dumps(out,indent=2))
 # Round each proposed turn angle to the verifier 64-bit grid, then emit exact decimal half turns.
 import decimal
 decimal.getcontext().prec=100
 lines=Path(meta['source']).read_text().splitlines()
 for j,ln in enumerate(meta['lines_zero_based']):
  if j in remove:lines[ln]='';continue
  orig=Fraction(meta['angles_turns'][j]);du=int(round(delta[j]*2.**24));val=orig+Fraction(du,1<<64)
  ss=lines[ln].split();ss[2]=str(decimal.Decimal(val.numerator*2)/decimal.Decimal(val.denominator));lines[ln]=' '.join(ss)
 (ROOT/(name+'.kmx')).write_text('\n'.join(s for s in lines if s)+'\n')
 print('WROTE',name,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--remove',type=int,nargs='*',default=[]);p.add_argument('--steps',type=int,default=35);a=p.parse_args();run(a.remove,a.steps)
