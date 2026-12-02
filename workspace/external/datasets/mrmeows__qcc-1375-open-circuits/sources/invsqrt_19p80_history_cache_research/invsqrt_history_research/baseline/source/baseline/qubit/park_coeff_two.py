from pathlib import Path
import json,itertools
p=Path(__file__).resolve().parents[1]
D=json.loads((p/'qubit'/'tables.json').read_text());vals={int(q):sum(b<<i for i,b in enumerate(v['values'])) for q,v in D.items()}
for a in range(8):vals[14+a]=sum(1<<i for i in range(256) if i>>a&1)
mask=(1<<256)-1

def make_basis(target):
 basis={}
 for q,v in [(-1,mask)]+[(q,v) for q,v in vals.items() if q!=target]:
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
out=[]
for t,tv in vals.items():
 if t<22:continue
 basis=make_basis(t);rt,ct=reduce(tv,basis)
 if not rt:out.append((t,None,sorted(ct)));continue
 pairs={}
 for a,b in itertools.combinations([q for q in vals if q!=t],2):
  rf,cf=reduce(vals[a]&vals[b],basis)
  if rf==rt:out.append((t,[[a,b]],sorted(ct^cf)))
  if (rt^rf) in pairs:
   pa,pb,pc=pairs[rt^rf]
   out.append((t,[[pa,pb],[a,b]],sorted(ct^cf^pc)))
  pairs[rf]=(a,b,cf)
print('up-to-two-product relations',len(out));print(out)
(p/'qubit'/'park_coeff_two_relations.json').write_text(json.dumps(out,indent=2))
