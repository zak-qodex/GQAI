#!/usr/bin/env python3
"""Search exact quadratic delta decoders and factor them into parity products."""
from pathlib import Path
import sys,time,json,itertools
import numpy as np
import delta_parking_probe as D
N=D.N

def factor(terms,linear,nq):
 edges={tuple(sorted(e)) for e in terms};linear=set(linear);products=[]
 while edges:
  a,b=min(edges);A={y if x==a else x for x,y in edges if a in (x,y)}-{b};B={y if x==b else x for x,y in edges if b in (x,y)}-{a}
  left=[a]+sorted(B);right=[b]+sorted(A);products.append([left,right])
  for i in left:
   for j in right:
    if i==j:
     if i in linear:linear.remove(i)
     else:linear.add(i)
    else:
     e=tuple(sorted((i,j)))
     if e in edges:edges.remove(e)
     else:edges.add(e)
 return products,sorted(linear)

def solve(q,target):
 nq=len(q);mask=(1<<N)-1;ids=[i for i in range(nq) if i!=target and q[i] not in (0,mask)];rng=np.random.default_rng(781125);ix=np.r_[np.arange(2048,dtype=np.uint32),rng.integers(0,N,size=8192,dtype=np.uint32)];sq=[]
 for v in q:
  raw=np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8);bits=(raw[ix>>3]>>(ix&7))&1;sq.append(int.from_bytes(np.packbits(bits,bitorder='little').tobytes(),'little'))
 features=[()]+[(i,) for i in ids]+list(itertools.combinations(ids,2));basis={}
 for ind,ft in enumerate(features):
  v=(1<<len(ix))-1 if len(ft)==0 else sq[ft[0]] if len(ft)==1 else sq[ft[0]]&sq[ft[1]];comb=1<<ind
  while v:
   k=v.bit_length()-1
   if k not in basis:basis[k]=(v,comb);break
   b,c=basis[k];v^=b;comb^=c
 v=sq[target];comb=0
 while v:
  k=v.bit_length()-1
  if k not in basis:return {'quadratic':False,'rank':len(basis),'features':len(features)}
  b,c=basis[k];v^=b;comb^=c
 fts=[f for i,f in enumerate(features) if comb>>i&1];val=0
 for f in fts:val^=mask if len(f)==0 else q[f[0]] if len(f)==1 else q[f[0]]&q[f[1]]
 if val!=q[target]:return {'quadratic':'sample_only','rank':len(basis),'features':len(features),'first_failing_x':(val^q[target]).bit_length()}
 linear=[f[0] for f in fts if len(f)==1];terms=[f for f in fts if len(f)==2];products,linear=factor(terms,linear,nq)
 return {'quadratic':True,'constant':() in fts,'linear':linear,'products':products,'and_count':len(products),'raw_products':len(terms),'rank':len(basis),'features':len(features)}
if __name__=='__main__':
 L=Path('baseline.kmx').read_text().splitlines();D.solve=solve;ps=D.checkpoints(L);r=D.scan(L,ps);Path('radical_linear/delta_quadratic.json').write_text(json.dumps(r,indent=2))
