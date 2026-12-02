#!/usr/bin/env python3
"""Coarse-table / fine-linear two-scale approximation.
The coarse quadratic is evaluated only at 2**split subsegment centers.
A linear correction then uses the short low-bit residual. Center-square terms
are sums of signed parity rows, not a full general multiplication.
"""
from pathlib import Path
import argparse,json,time,math
import numpy as np
from linear_model import rd

def plan(db,k,f2,f1,fy):
 hi=list(range(db-k,db));lo=list(range(db-k));pairs=[(i,j) for i in hi for j in hi if i<j]
 return hi,lo,pairs

def pipeline(K2,K1,db,k,f2,f1,fy):
 d=np.arange(1<<db,dtype=np.int64);hi,lo,pairs=plan(db,k,f2,f1,fy);sig=[2*((d>>i)&1)-1 for i in range(db)]
 R=K1-sum(sig[i]*rd(K2,f2+21-i-f1) for i in hi)
 Q=sum(sig[i]*rd(K1,f1+22-i-fy) for i in hi)
 Q+=sum((2*(((d>>i)^(d>>j))&1)-1)*rd(K2,f2+43-i-j-fy) for i,j in pairs)
 coarse=Q.copy()
 Q+=sum(sig[i]*rd(R,f1+22-i-fy) for i in lo)
 return R,Q,coarse

def tables(address_bits=7,split=3,f2=9,f1=19,fy=28,search=3):
 db=21-address_bits;d=np.arange(1<<db,dtype=np.int64);hi,lo,pairs=plan(db,split,f2,f1,fy);sig=[2*((d>>i)&1)-1 for i in range(db)];pair_sig=[2*(((d>>i)^(d>>j))&1)-1 for i,j in pairs]
 rows=[];worst=0;minmargin=1
 for e in range(2):
  scale=2**((e-1)/2)
  for a in range(1<<address_bits):
   M=1+(a*(1<<db)+d)*2.**-21;target=scale/np.sqrt(M);tgt=target*2**fy;mid=float((M[0]+M[-1])/2);h=(M[-1]-M[0])*.5;off=h*math.sqrt(3)/2
   fm=scale/math.sqrt(mid-off);f0=scale/math.sqrt(mid);fp=scale/math.sqrt(mid+off);C1=(fm-fp)/(2*off);C2=(fm+fp-2*f0)/(2*off*off)
   kc1=round(C1*2**f1);kc2=round(C2*2**f2);best=None
   for K2 in range(kc2-2,kc2+3):
    rcorr=sum(sig[i]*rd(K2,f2+21-i-f1) for i in hi)
    qc=sum(ps*rd(K2,f2+43-i-j-fy) for ps,(i,j) in zip(pair_sig,pairs))
    for K1 in range(kc1-search,kc1+search+1):
     R=K1-rcorr;Q=qc+sum(sig[i]*rd(K1,f1+22-i-fy) for i in hi);coarse=Q.copy();Q+=sum(sig[i]*rd(R,f1+22-i-fy) for i in lo);z=tgt+Q;k0=round(float((z.min()+z.max())*.5))
     for K0 in range(k0-1,k0+2):
      err=((K0-Q)*2.**-fy-target)/target;v=float(np.max(np.abs(err)))
      if best is None or v<best[0]:best=(v,K2,K1,K0,int(Q.min()),int(Q.max()),int(R.min()),int(R.max()),int(coarse.min()),int(coarse.max()),float(np.min(target*2**-24-np.abs((K0-Q)*2.**-fy-target))))
   rows.append(best[1:-1]);worst=max(worst,best[0]);minmargin=min(minmargin,best[-1])
 return {'address_bits':address_bits,'db':db,'split':split,'f2':f2,'f1':f1,'fy':fy,'rows':rows,'worst_ratio':worst*2**24,'minimum_normalized_margin':minmargin}

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--address',type=int,default=7);ap.add_argument('--split',type=int,default=3);ap.add_argument('--f2',type=int,default=9);ap.add_argument('--f1',type=int,default=19);ap.add_argument('--fy',type=int,default=28);ap.add_argument('--output');a=ap.parse_args();t=time.monotonic();data=tables(a.address,a.split,a.f2,a.f1,a.fy);out=a.output or f'radical_linear/two_a{a.address}_s{a.split}_c{a.f2}_r{a.f1}_y{a.fy}.json';Path(out).write_text(json.dumps(data));print({k:v for k,v in data.items() if k!='rows'},'seconds',time.monotonic()-t,flush=True)
