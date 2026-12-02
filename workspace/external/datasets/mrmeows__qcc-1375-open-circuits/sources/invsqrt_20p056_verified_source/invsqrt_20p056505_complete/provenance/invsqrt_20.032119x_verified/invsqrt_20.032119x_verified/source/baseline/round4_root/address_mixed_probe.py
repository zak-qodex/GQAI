"""Exact sample-space feasibility for inverse-address decoders using Horner R.

The sample gives a necessary condition only. Any emitted relation is then
checked independently over every legal x before it is called a certificate.
"""
from pathlib import Path
import itertools,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
import address_quadratic as A
from address_probe import LW,RW

def main():
 t0=time.time();z=np.load(ROOT/'radical_phase/address_state.npz');bits=z['bits'];n=bits.shape[1]
 ix=np.unique(np.r_[np.arange(4096),np.random.default_rng(4201).integers(0,n,16000)])
 values={q:int.from_bytes(np.packbits(bits[q,ix],bitorder='little').tobytes(),'little') for q in range(bits.shape[0])}
 full=(1<<len(ix))-1
 hc=json.loads((ROOT/'radical_newton/address_helper_scratch.json').read_text())
 def pv(ks):
  v=0
  for q in ks:v^=values[q]
  return v
 for h in hc['helpers']:values[h['target']]=pv(h['left'])&pv(h['right'])
 records=[]
 for label,variables in [('L_R',LW+RW),('L_R_helpers',LW+RW+[1000,1001,1002]),('all_noaddr',[q for q in range(78) if q not in range(14,22) and values[q]]+[1000,1001,1002])]:
  variables=list(dict.fromkeys(variables));lin={};nvar=len(variables);A.add(lin,full,1<<nvar)
  for i,q in enumerate(variables):A.add(lin,values[q],1<<i)
  pairs=list(itertools.combinations(range(nvar),2));qb={};ker=[]
  for k,(i,j) in enumerate(pairs):
   v,_=A.reduce(lin,values[variables[i]]&values[variables[j]])
   v,co=A.add(qb,v,1<<k)
   if not v:ker.append(co)
  targets=[]
  for q in range(14,22):
   v,_=A.reduce(lin,values[q]);v,co=A.reduce(qb,v)
   targets.append(dict(target=q,quadratic=not bool(v),initial_rank=A.rank(A.matrix(co,pairs,nvar)) if not v else None))
  r=dict(label=label,variables=variables,linear_rank=len(lin),quadratic_rank=len(qb),nullity=len(ker),targets=targets,seconds=time.time()-t0,samples=len(ix))
  records.append(r);print(json.dumps(r),flush=True)
 (ROOT/'round4_root/address_mixed_probe.json').write_text(json.dumps(records,indent=2)+'\n')

if __name__=='__main__':main()
