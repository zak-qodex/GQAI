"""Find exact quadratic redundancy at peak-width checkpoints."""
from pathlib import Path
import sys,json,time,collections,itertools
import numpy as np
import os
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'baseline/source/baseline'
os.chdir(BASE)
sys.path[:0]=[str(BASE/'round7_arithmetic'),str(BASE/'radical_norm')]
import address_inplace_physical as I
import borrow_allocator as B
ls=(ROOT/'historical_input_19p507.kmx').read_text().splitlines();counts=B.live_count(ls)
peaks=[]
for i,c in enumerate(counts):
 if c==63 and (i==0 or counts[i-1]<63):peaks.append(i)
print('peak_starts',len(peaks),flush=True)
# Major load blocks and longest high-width intervals first.
at=set(peaks[:32]+[17400,18000,24000,25000])
N=I.P.N;F=I.P.MASK;xs=np.arange(1,N+1,dtype=np.uint32);state=I.initial(ls,xs);stack=[]
rng=np.random.default_rng(219185);ids=np.unique(np.r_[np.arange(512),rng.integers(0,N,4096)])
records=[];start=time.monotonic()
def sig(v):
 ar=np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8)
 return int.from_bytes(np.packbits((ar[ids//8]>>(ids%8))&1,bitorder='little').tobytes(),'little')
for i,l in enumerate(ls):
 if i in at:
  sv=[sig(v)for v in state];basis={}
  for j,v in [(63,(1<<len(ids))-1)]+list(enumerate(sv)):
   c=1<<j
   while v:
    k=v.bit_length()-1
    if k in basis:v^=basis[k][0];c^=basis[k][1]
    else:basis[k]=(v,c);break
  ans=[]
  for a,b in itertools.combinations([q for q,v in enumerate(state)if v not in (0,F)],2):
   v=sv[a]&sv[b];c=0
   while v:
    k=v.bit_length()-1
    if k not in basis:break
    r,e=basis[k];v^=r;c^=e
   if v or not c:continue
   y=F if c>>63&1 else 0
   for q in range(63):
    if c>>q&1:y^=state[q]
   if y!=state[a]&state[b]:continue
   for t in range(63):
    if t in (a,b)or not(c>>t&1):continue
    # Potential end of a simple unmodified-controls compression window.
    dep={a,b}|{q for q in range(63)if q!=t and c>>q&1}
    end=i+1
    for end in range(i,len(ls)):
     op=ls[end].split()[0];ws=B.qs(ls[end])
     if t in ws:break
     writes=set()
     if op in ('X','CX','CCX','R','HMR'):writes={ws[-1]}
     elif op in ('SWAP','CSWAP'):writes=set(ws[-2:])
     if writes&dep:break
    if end>i+3:ans.append(dict(a=a,b=b,target=t,parity=[q for q in range(63)if q!=t and c>>q&1],constant=bool(c>>63&1),end=end,length=end-i))
  ans.sort(key=lambda x:x['length'],reverse=True)
  records.append(dict(line=i,matches=len(ans),best=ans[:12]));print(i,len(ans),ans[:1],flush=True)
 I.small_step(state,l,F,stack)
(ROOT/'new/compress_probe.json').write_text(json.dumps(records,indent=2));print('seconds',time.monotonic()-start,flush=True)
