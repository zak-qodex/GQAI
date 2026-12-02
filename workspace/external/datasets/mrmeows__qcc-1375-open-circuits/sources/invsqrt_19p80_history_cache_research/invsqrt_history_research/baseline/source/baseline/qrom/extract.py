from pathlib import Path
import json
lines=Path(__file__).resolve().parents[1].joinpath('baseline.kmx').read_text().splitlines()
mask=(1<<256)-1
s=[0]*78
for j in range(8):s[14+j]=sum(1<<i for i in range(256) if i>>j&1)
for line in lines[242:6866]:
 p=line.split();o=p[0];qs=[int(x[1:]) for x in p[1:] if x.startswith('q')]
 if o=='X':s[qs[0]]^=mask
 elif o=='CX':s[qs[1]]^=s[qs[0]]
 elif o=='CCX':s[qs[2]]^=s[qs[0]]&s[qs[1]]
 elif o in ('HMR','R'):s[qs[0]]=0
 elif o!='CZ':raise ValueError(line)
nonzero={q:x for q,x in enumerate(s) if x and q>=22}
print('nonzero outputs',len(nonzero),'qubits',list(nonzero))
piv={};relations=[]
def add(v,label):
 orig=label
 while v:
  k=v.bit_length()-1
  if k not in piv:piv[k]=(v,label);return
  vv,ll=piv[k];v^=vv;label^=ll
 relations.append((orig,label))
add(mask,1)
for q in range(14,22):add(s[q],1<<(q+1))
for q,x in nonzero.items():add(x,1<<(q+1))
print('rank affine+outputs',len(piv),'relations',[[i-1 for i in range(79) if lab>>i&1] for orig,lab in relations])
out=list(nonzero)
table=[sum(((s[q]>>i)&1)<<j for j,q in enumerate(out)) for i in range(256)]
Path(__file__).with_name('qrom1_table.json').write_text(json.dumps({'outputs':out,'table':table,'start':242,'stop':6866},indent=2))
