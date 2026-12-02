from pathlib import Path
import json,itertools,time
from park_coeff import vals,mask,make_basis,reduce,p
out=[];t0=time.time()
for target,tv in vals.items():
 if target<22 or target in [39,40,76]:continue
 basis=make_basis(target);rt,ct=reduce(tv,basis)
 inds=[q for q in vals if q!=target];red={}
 for i in inds:
  for j in inds:
   if i<=j:red[i,j]=reduce(vals[i]&vals[j],basis)
 def get(i,j):return red[min(i,j),max(i,j)]
 found=None
 for i,j in itertools.combinations(inds,2):
  seen={}
  for k in inds:
   a,ca=get(i,k);b,cb=get(j,k);d=a^b;c=ca^cb
   if (rt^d) in seen:
    l,cc=seen[rt^d]
    found=dict(target=target,left=[i,j],right=[l,k],linear=sorted(ct^c^cc));break
   seen[d]=(k,c)
  if found:break
 if found:out.append(found);print(found,flush=True)
print('found',len(out),'seconds',time.time()-t0)
(p/'qubit'/'park_xor_product_relations.json').write_text(json.dumps(out,indent=2))
