from pathlib import Path
import json,itertools,time
p=Path(__file__).resolve().parents[1]
D=json.loads((p/'qubit'/'tables.json').read_text());C=json.loads((p/'gate'/'curvature_table.json').read_text())
removed=set([37,38,39,40,57,58,67,76])|set(C['outputs'])
vals={int(q):sum(b<<i for i,b in enumerate(v['values'])) for q,v in D.items() if int(q) not in removed}
for j,q in enumerate(C['outputs']):vals[q]=sum(((v>>j)&1)<<i for i,v in enumerate(C['table']))
for a in range(8):vals[14+a]=sum(1<<i for i in range(256) if i>>a&1)
mask=(1<<256)-1

def basis_excluding(t):
 basis={}
 for q,v in [(-1,mask)]+[(q,v) for q,v in vals.items() if q!=t]:
  combo={q}
  while v:
   k=v.bit_length()-1
   if k not in basis:basis[k]=(v,combo);break
   b,c=basis[k];v^=b;combo^=c
 return basis

def reduce(v,basis):
 combo=set()
 for k,(b,c) in sorted(basis.items(),reverse=True):
  if v>>k&1:v^=b;combo^=c
 return v,combo
out=[];t0=time.time()
for t in C['outputs']:
 basis=basis_excluding(t);rt,ct=reduce(vals[t],basis)
 if not rt:out.append(dict(target=t,left=[],right=[],linear=sorted(ct)));continue
 inds=[q for q in vals if q!=t];red={}
 for a,b in itertools.combinations_with_replacement(inds,2):red[min(a,b),max(a,b)]=reduce(vals[a]&vals[b],basis)
 get=lambda a,b:red[min(a,b),max(a,b)]
 simple=[]
 for (a,b),(rr,cc) in red.items():
  if rr==rt:simple.append(dict(target=t,left=[a],right=[b],linear=sorted(ct^cc)))
 if simple:out+=simple;print(t,'oneproducts',simple,flush=True);continue
 found=[]
 for i,j in itertools.combinations(inds,2):
  seen={}
  for k in inds:
   a,ca=get(i,k);b,cb=get(j,k);d=a^b;c=ca^cb
   if (rt^d) in seen:
    l,cc=seen[rt^d];found.append(dict(target=t,left=[i,j],right=[l,k],linear=sorted(ct^c^cc)))
   seen[d]=(k,c)
 if found:
  best=min(found,key=lambda r:len(r['linear'])+len(r['left'])+len(r['right']));out.append(best);print(t,'xorproduct',best,flush=True)
print('found',len(out),'seconds',time.time()-t0)
(p/'qubit'/'curvature_relations.json').write_text(json.dumps(out,indent=2))
