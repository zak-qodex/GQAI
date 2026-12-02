from pathlib import Path
import json,sys,itertools
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_linear'),str(ROOT/'radical_phase'),str(ROOT/'radical_newton'),str(ROOT/'qubit')]
import phase_lword_park as P
import curvature_arbitrary_product as G
L=(ROOT/'radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines();start,end=P.boundaries(L)
before,after,tables=P.checkpoint_tables(L,start,end,[])
touched=set(q for line in L[start:end] for q in P.qs(line));targets=[q for q in tables if q>=22 and q not in touched]
mask=(1<<256)-1;res=[]
for target in targets:
 inputs=[];base={}
 for q in [-1]+[q for q in tables if q!=target]:
  v=mask if q==-1 else tables[q]
  if G.add(base,v,1<<len(inputs)):inputs.append((q,v))
 n=len(inputs);rem=G.reduce(tables[target],base)[0]
 if not rem:
  _,c=G.reduce(tables[target],base);linear=[q for j,(q,v) in enumerate(inputs) if c>>j&1];res.append(dict(target=target,products=[],linear=linear,toffolis=0));continue
 prod=[[G.reduce(u&v,base)[0] for q,v in inputs] for p,u in inputs]
 found=None
 for count in [1,2,3]:
  for inds in itertools.combinations(range(1,n),count):
   basis={}
   for j in range(n):
    v=0
    for i in inds:v^=prod[i][j]
    G.add(basis,v,1<<j)
   r,sol=G.reduce(rem,basis)
   if r:continue
   left=[inputs[i][0] for i in inds];right=[q for j,(q,v) in enumerate(inputs) if sol>>j&1]
   a=b=0
   for i in inds:a^=inputs[i][1]
   for j,(q,v) in enumerate(inputs):
    if sol>>j&1:b^=v
   r,lc=G.reduce(tables[target]^(a&b),base);assert r==0
   linear=[q for j,(q,v) in enumerate(inputs) if lc>>j&1]
   found=dict(target=target,products=[[left,right]],linear=linear,toffolis=1);break
  if found:break
  if count==2:break
 if found:res.append(found);print('FOUND',found,flush=True)
 else:print('NONE',target,flush=True)
(ROOT/'round3_memory/phase_first_oneproduct.json').write_text(json.dumps(dict(start=start,end=end,targets=targets,relations=res),indent=2))
