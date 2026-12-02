from pathlib import Path
import json,itertools,time
p=Path(__file__).resolve().parents[1];C=json.loads((p/'gate'/'curvature_table.json').read_text())
vals={q:sum(((v>>j)&1)<<i for i,v in enumerate(C['table'])) for j,q in enumerate(C['outputs'])}
for a in range(8):vals[14+a]=sum(1<<i for i in range(256) if i>>a&1)
mask=(1<<256)-1

def add(basis,v,combo):
 while v:
  k=v.bit_length()-1
  if k not in basis:basis[k]=(v,combo);return True
  b,c=basis[k];v^=b;combo^=c
 return False

def reduce(v,basis):
 combo=0
 for k,(b,c) in sorted(basis.items(),reverse=True):
  if v>>k&1:v^=b;combo^=c
 return v,combo

def search(target,maxweight=20,coarse=True):
 inputs=[];base={};nvars=0
 keys=[-1]+[q for q in vals if q!=target and (not coarse or all(((vals[q]>>i)&255) in [0,255] for i in range(0,256,8)))]
 for q in keys:
  v=mask if q==-1 else vals[q]
  if add(base,v,1<<len(inputs)):inputs.append((q,v))
 n=len(inputs);rt,ct=reduce(vals[target],base)
 if not rt:return dict(target=target,left=[],right=[],linear=[q for i,(q,v) in enumerate(inputs) if ct>>i&1])
 prods=[[reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs]
 tried=0;t0=time.time()
 for weight in range(1,min(n,maxweight)+1):
  for inds in itertools.combinations(range(1,n),weight): # omit constant from left factor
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
    result=dict(target=target,left=[q for j,(q,w) in enumerate(inputs) if ubits>>j&1],right=[q for j,(q,w) in enumerate(inputs) if vbits>>j&1],linear=[q for j,(q,w) in enumerate(inputs) if wbits>>j&1],tried=tried,basis=n,seconds=time.time()-t0)
    return result
 return dict(target=target,found=False,tried=tried,basis=n,seconds=time.time()-t0)
if __name__=='__main__':
 out=[]
 for q in C['outputs']:
  result=search(q,maxweight=6,coarse=(q not in [44,57,58,59]));out.append(result);print(result,flush=True)
 (p/'qubit'/'curvature_arbitrary_product_relations.json').write_text(json.dumps(out,indent=2))
