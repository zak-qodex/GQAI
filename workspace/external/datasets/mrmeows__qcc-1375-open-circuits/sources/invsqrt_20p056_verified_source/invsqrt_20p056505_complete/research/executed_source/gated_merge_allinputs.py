from pathlib import Path
import sys,json,re,time,itertools
import numpy as np
R=Path('/mnt/data/plateau_break');B=R/'recovered/invsqrt_20.032119x_verified/invsqrt_20.032119x_verified';S=B/'source';sys.path[:0]=[str(S/'baseline/round7_arithmetic'),str(S/'baseline/qubit')];import os;os.chdir(S/'baseline');import address_inplace_physical as I
L=(S/'invsqrt.kmx').read_text().splitlines();st=I.full_at(L,17582);N=3133452;MASK=(1<<N)-1
D=np.load(R/'source44/phase.npz');met=json.loads((R/'source44/phase_rots.json').read_text());fine=[j for j,r in enumerate(met)if r['fine']];F=D['bits'][:,fine];assert F.shape[1]==44
A=sum(F[:,j].astype(np.uint32)<<j for j in range(15));V=sum(F[:,15+j].astype(np.uint32)<<j for j in range(29))
def pack(v):return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder='little').tobytes(),'little')
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
def add(b,v,c):
 while v:
  p=v.bit_length()-1
  if p not in b:b[p]=(v,c);return True
  bv,bc=b[p];v^=bv;c^=bc
 return False
def red(b,v):
 c=0
 while v:
  p=v.bit_length()-1
  if p not in b:return v,c
  bv,bc=b[p];v^=bv;c^=bc
 return 0,c
# q14..q59 coefficients and retained exponent controls; q60 is old range flag.
allowed=list(range(61));vals={q:unpack(st[q])for q in allowed};reports=[];rng=np.random.default_rng(9238)
for m in range(3,12):
 U=A+((V>> (29-m))<<(11-m));d=U^A;size=min(N,(1<<(2*m))-1);idx=np.unique(np.r_[np.arange(min(size,2048)),rng.integers(0,size,min(size,4096))]);full=(1<<len(idx))-1
 linear={};add(linear,full,0);coords=[]
 for q in allowed:
  if add(linear,pack(vals[q][idx]),0):coords.append(q)
 terms=[()]+[(q,)for q in coords]+list(itertools.combinations(coords,2));base={};sv={q:pack(vals[q][idx])for q in coords}
 for k,term in enumerate(terms):
  v=full
  for q in term:v&=sv[q]
  add(base,v,1<<k)
 rec=dict(merge_original_rotations=m,total_rotations=44-m,range_max=size,condition_sample=len(idx),affine_dimension=len(coords),quadratic_rank=len(base),deltas=[])
 for j in range(15):
  target=(d>>j)&1
  if not np.any(target):continue
  assert not target[size:].any()
  rem,c=red(base,pack(target[idx]));r=dict(high_bit=j,popcount=int(target.sum()),quadratic_on_condition=not bool(rem))
  if not rem:
   selected=[terms[k]for k in range(len(terms))if c>>k&1];v=0
   for term in selected:
    vv=MASK
    for q in term:vv&=st[q]
    v^=vv
   v&=(1<<size)-1
   r.update(full_domain_pass=v==pack(target),products=sum(len(t)==2 for t in selected),terms=selected)
  rec['deltas'].append(r)
 reports.append(rec);print(json.dumps({**rec,'deltas':[{k:v for k,v in r.items()if k!='terms'}for r in rec['deltas']]},indent=1),flush=True)
(R/'gated_merge_allinputs.json').write_text(json.dumps(reports,indent=2))
