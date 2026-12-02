#!/usr/bin/env python3
"""Exhaustive delta-input reconstruction checks at inverse-row checkpoints."""
from pathlib import Path
import argparse,json,itertools,re,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['qubit','phase']:sys.path.insert(0,str(ROOT/d))
import optimize_memory as M
N=3133452

def checkpoints(L):
 out=[]
 for q in range(14):
  spans=[];i=8608
  while i<min(15000,len(L)):
   if L[i].startswith(f'CX q{q} '):
    s=i
    while i<len(L) and L[i].startswith(f'CX q{q} '):i+=1
    if i-s>=5:spans.append((s,i))
   else:i+=1
  if len(spans)<4:continue
  start=spans[1][1]+5
  stop=next(i for i in range(start,len(L)) if q in M.qs(L[i]))
  assert stop>start
  out.append(dict(target=q,park=start,restore=stop))
 return out

def samples(q):
 rng=np.random.default_rng(651268);ix=np.r_[np.arange(64,dtype=np.uint32),rng.integers(0,N,size=768,dtype=np.uint32)]
 out=[]
 for v in q:
  raw=np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8);bits=(raw[ix>>3]>>(ix&7))&1;out.append(int.from_bytes(np.packbits(bits,bitorder='little').tobytes(),'little'))
 return out,(1<<len(ix))-1

def solve(q,target):
 sq,smask=samples(q);mask=(1<<N)-1;nq=len(q);ids=[i for i in range(nq) if i!=target and q[i]!=0 and q[i]!=mask];basis={}
 for i,v in [(-1,smask)]+[(i,sq[i]) for i in ids]:
  comb=1<<(nq if i==-1 else i)
  while v:
   k=v.bit_length()-1
   if k not in basis:basis[k]=(v,comb);break
   b,c=basis[k];v^=b;comb^=c
 def reduce(v):
  comb=0
  for k,(b,c) in sorted(basis.items(),reverse=True):
   if v>>k&1:v^=b;comb^=c
  return v,comb
 rv,rc=reduce(sq[target])
 def check(left,right,comb):
  lv=rr=0
  for i in left:lv^=q[i]
  for j in right:rr^=q[j]
  val=(lv&rr)^(mask if comb>>nq&1 else 0)
  for k in ids:
   if comb>>k&1:val^=q[k]
  if val==q[target]:return dict(product=None if not left else [list(left),list(right)],constant=bool(comb>>nq&1),linear=[k for k in ids if comb>>k&1])
 if rv==0:
  ans=check([],[],rc)
  if ans:return ans
 red={}
 for i,j in itertools.combinations(ids,2):
  r,c=reduce(sq[i]&sq[j]);red[i,j]=(r,c)
  if r==rv:
   ans=check([i],[j],rc^c)
   if ans:return ans
 def get(i,j):return (0,1<<i) if i==j else red[min(i,j),max(i,j)]
 for left in [(i,) for i in ids]+list(itertools.combinations(ids,2)):
  seen={}
  for j in ids:
   r=c=0
   for i in left:
    rr,cc=get(i,j);r^=rr;c^=cc
   if (rv^r) in seen:
    k,ck=seen[rv^r]
    if set(left).isdisjoint([j,k]):
     ans=check(left,[j,k],rc^c^ck)
     if ans:return ans
   seen[r]=(j,c)
 return None

def scan(L,points):
 mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);nq=1+max(map(int,M.QRE.findall('\n'.join(L))));q=[0]*nq
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 at={p['restore']:p for p in points};stack=[];t0=time.monotonic()
 for ix,line in enumerate(L):
  if ix in at:
   p=at[ix];p['expression']=solve(q,p['target']);print(p,'seconds',time.monotonic()-t0,flush=True)
  if ix>max(at):break
  op=line.split()[0];v=M.qs(line)
  if op=='X':q[v[0]]^=mask
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op=='CSWAP':
   c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
  elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
  elif op in ['R','HMR']:q[v[0]]=0
  elif op=='PUSH_CONDITION':stack.append(list(q))
  elif op=='POP_CONDITION':assert stack.pop()==q,ix
 return points

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--input',default='baseline.kmx');ap.add_argument('--output',default='radical_linear/delta_parking.json');a=ap.parse_args();L=Path(a.input).read_text().splitlines();ps=checkpoints(L);print('checkpoints',ps,flush=True);result=scan(L,ps);Path(a.output).write_text(json.dumps(dict(input=a.input,verified_inputs=N,points=result),indent=2))
