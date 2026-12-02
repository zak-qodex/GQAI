from pathlib import Path
import sys,json,re
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'radical_norm'),str(ROOT/'qubit')]
from address_probe import states_at,N
from address_park import outer_runs
import borrow_allocator as B
import curvature_arbitrary_product as G
L=(ROOT/'radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines();runs=outer_runs(L);first=next(i for i,l in enumerate(L) if l=='CCX q64 q58 q69');last=next(i+1 for i in range(first,len(L)) if L[i]=='CZ q64 q58 if b0')
a=states_at(L,first);b=states_at(L,last)
entry=next(i for i,l in enumerate(L) if l=='HMR q20 b326');h=states_at(L,entry)
hw=[54,55,37,64,38,56,60]
for i,q in enumerate(hw):a.append(h[q]);b.append(h[q])
mx=len(a);mask=(1<<N)-1
eligible=[q for q in range(mx) if a[q] and a[q]==b[q]]
touched={q for line in L[first:last] for q in B.qs(line)}
targets=list(range(len(a)-len(hw),len(a)))[::-1]
eligible=[q for q in eligible if q < len(a)-len(hw)]
print('ELIGIBLE',eligible,'targets',targets,flush=True)
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(20261026).integers(1,N+1,size=12288)])-1
idx=xs//8;bit=xs%8;sigs=[]
for value in a:
 ar=np.frombuffer(value.to_bytes((N+7)//8,'little'),dtype=np.uint8)
 sigs.append(int.from_bytes(np.packbits((ar[idx]>>bit)&1,bitorder='little').tobytes(),'little'))
smask=(1<<len(xs))-1
results=[]
for target in targets:
 cols=[(-1,smask)]+[(q,sigs[q]) for q in eligible if q!=target]
 basis={};features=[]
 for q,v in cols:
  i=len(features);features.append([q]);G.add(basis,v,1<<i)
 for j,(q,v) in enumerate(cols[1:],1):
  for p,w in cols[1:j]:
   i=len(features);features.append([q,p]);G.add(basis,v&w,1<<i)
 residual,coeff=G.reduce(sigs[target],basis)
 rec=dict(target=target,rank=len(basis),sample_representable=not residual)
 if not residual:
  terms=[f for j,f in enumerate(features) if coeff>>j&1];v=0
  for t in terms:
   if len(t)==1:v^=mask if t[0]==-1 else a[t[0]]
   else:v^=a[t[0]]&a[t[1]]
  rec.update(full_domain_match=v==a[target],terms=terms,quadratic_terms=sum(len(t)==2 for t in terms))
 print({k:v for k,v in rec.items() if k!='terms'},flush=True);results.append(rec)
 if rec.get('full_domain_match'):eligible.append(target)
(ROOT/'round3_memory/phase_h_quadratic_probe.json').write_text(json.dumps(dict(checkpoint=first,Hsource=entry,Hmap={str(len(a)-len(hw)+i):q for i,q in enumerate(hw)},eligible=eligible,results=results),indent=2))
