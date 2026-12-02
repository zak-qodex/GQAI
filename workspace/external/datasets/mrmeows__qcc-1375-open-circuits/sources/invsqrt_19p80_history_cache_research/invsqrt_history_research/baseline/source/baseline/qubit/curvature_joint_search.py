from pathlib import Path
import json,itertools,time
from curvature_arbitrary_product import C,vals,mask,add,reduce,p
D=json.loads((p/'qubit'/'tables.json').read_text())
for q in [45,77,70,46,47,73,48]:vals[q]=sum(b<<i for i,b in enumerate(D[str(q)]['values']))

def solve(target,omitted,maxweight=4):
 inputs=[];base={}
 for q in [-1]+[q for q in vals if q not in omitted]:
  v=mask if q==-1 else vals[q]
  if add(base,v,1<<len(inputs)):inputs.append((q,v))
 n=len(inputs);rt,ct=reduce(vals[target],base)
 if not rt:return dict(target=target,left=[],right=[],linear=[q for i,(q,v) in enumerate(inputs) if ct>>i&1])
 prods=[[reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs]
 tried=0;t0=time.time()
 for weight in range(1,min(n,maxweight)+1):
  for inds in itertools.combinations(range(1,n),weight):
   rem=[0]*n;u=0;ubits=0
   for i in inds:
    u^=inputs[i][1];ubits^=1<<i
    for j in range(n):rem[j]^=prods[i][j]
   pb={}
   for j,r in enumerate(rem):add(pb,r,1<<j)
   rr,vbits=reduce(rt,pb);tried+=1
   if not rr:
    v=0
    for j,(q,w) in enumerate(inputs):
     if vbits>>j&1:v^=w
    rf,wbits=reduce(vals[target]^(u&v),base);assert not rf
    return dict(target=target,left=[q for j,(q,w) in enumerate(inputs) if ubits>>j&1],right=[q for j,(q,w) in enumerate(inputs) if vbits>>j&1],linear=[q for j,(q,w) in enumerate(inputs) if wbits>>j&1],tried=tried,basis=n,seconds=time.time()-t0)
 return dict(target=target,found=False,tried=tried,basis=n,seconds=time.time()-t0)
if __name__=='__main__':
 omitted=[42,44,67,75,76]
 results=[]
 for q in [63,71,72,68,57,58,59]:
  r=solve(q,omitted+[q]);results.append(r);print(r,flush=True)
 (p/'qubit'/'curvature_joint_relations.json').write_text(json.dumps(results,indent=2))
