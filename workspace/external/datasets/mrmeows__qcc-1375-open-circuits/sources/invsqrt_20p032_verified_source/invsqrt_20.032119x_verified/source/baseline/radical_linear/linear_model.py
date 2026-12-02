#!/usr/bin/env python3
"""Integer piecewise-linear model, independent of the existing quadratic design.
Normalized M=x*2**leading_zeroes/2**21 in [1,2). We model f(M)=1/sqrt(M),
then apply normalization/parity scale in the quantum phase stage.
"""
from pathlib import Path
import argparse,json,math,time
import numpy as np

def rd(v,s):
 if s<0:return v<<(-s)
 return (v>>s)+((v>>(s-1))&1) if s else v

def tables(address_bits=10,slope_precision=17,result_precision=29,search=2):
 db=21-address_bits;n=1<<address_bits;d=np.arange(1<<db,dtype=np.int64);sig=[2*((d>>i)&1)-1 for i in range(db)];sh=[slope_precision+22-i-result_precision for i in range(db)]
 rows=[];worst=0.;minmargin=1.;maxm=0
 for a in range(n):
  M=1+(a*(1<<db)+d)*2.**-21;target=1/np.sqrt(M);tgt=target*2**result_precision;mid=float((M[0]+M[-1])/2);kc=round(.5*mid**-1.5*2**slope_precision);best=None
  for k in range(kc-search,kc+search+1):
   q=sum(sig[i]*rd(k,sh[i]) for i in range(db));z=tgt+q;k0=round(float((z.min()+z.max())*.5))
   for K0 in range(k0-1,k0+2):
    err=((K0-q)*2.**-result_precision-target)/target;v=float(np.max(np.abs(err)))
    if best is None or v<best[0]:best=(v,k,K0,int(q.min()),int(q.max()),int(np.argmax(np.abs(err))))
  rows.append(best[1:5]);worst=max(worst,best[0]);minmargin=min(minmargin,float(np.min(target*2**-24-np.abs((best[2]-sum(sig[i]*rd(best[1],sh[i]) for i in range(db)))*2.**-result_precision-target))))
  if best[0]==worst:maxm=a*(1<<db)+best[5]
 return {'address_bits':address_bits,'db':db,'slope_precision':slope_precision,'result_precision':result_precision,'rows':rows,'worst_ratio':worst*2**24,'worst_mantissa':maxm,'minimum_normalized_margin':minmargin}

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--address',type=int,default=10);ap.add_argument('--slope',type=int,default=17);ap.add_argument('--precision',type=int,default=29);ap.add_argument('--output');a=ap.parse_args();t=time.monotonic();data=tables(a.address,a.slope,a.precision);out=a.output or f'radical_linear/tables_a{a.address}_r{a.slope}_y{a.precision}.json';Path(out).write_text(json.dumps(data));print({k:v for k,v in data.items() if k!='rows'},'seconds',time.monotonic()-t,flush=True)
