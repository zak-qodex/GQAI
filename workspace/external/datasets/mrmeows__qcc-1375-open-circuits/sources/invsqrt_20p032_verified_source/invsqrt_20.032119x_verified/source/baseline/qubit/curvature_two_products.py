from pathlib import Path
import json,itertools,time
from curvature_relations import vals,mask,basis_excluding,reduce,C,p
out=[]
for t in C['outputs']:
 basis=basis_excluding(t);rt,ct=reduce(vals[t],basis)
 if not rt:continue
 pairs={};found=[]
 for a,b in itertools.combinations([q for q in vals if q!=t],2):
  rf,cf=reduce(vals[a]&vals[b],basis)
  if rt^rf in pairs:
   pa,pb,pc=pairs[rt^rf]
   found.append(dict(target=t,products=[[pa,pb],[a,b]],linear=sorted(ct^cf^pc)))
  pairs[rf]=(a,b,cf)
 if found:
  best=min(found,key=lambda r:len(r['linear']));out.append(best);print(best,flush=True)
(p/'qubit'/'curvature_two_product_relations.json').write_text(json.dumps(out,indent=2))
