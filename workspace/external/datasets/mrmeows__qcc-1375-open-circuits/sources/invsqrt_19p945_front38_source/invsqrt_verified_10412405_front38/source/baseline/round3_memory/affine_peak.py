from pathlib import Path
import json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B
N=3133452

def run(path,outpath):
 lines=Path(path).read_text().splitlines();mx=max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))));mask=(1<<N)-1
 xs=np.arange(1,N+1,dtype=np.uint32);rx=np.random.default_rng(20261026).integers(1,N+1,size=512,dtype=np.uint32);smask=(1<<len(rx))-1
 sample_count=len(rx)
 states=[]
 for x in [xs,rx]:
  q=[0]*(mx+1)
  for i in range(22):q[i]=int.from_bytes(np.packbits(((x>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
  states.append(q)
 full,sample=states;active=set(range(22));stack=[];results=[];last_count=22;best=999
 for ix,line in enumerate(lines):
  p=line.split();op=p[0];qq=B.qs(line)
  if op not in ['REGISTER','APPEND_TO_REGISTER','INFO_TAG']:active.update(qq)
  n=len(active)
  check=n>=68 and (last_count<68 or op in ['CCX','CSWAP'])
  if check:
   while True:
    basis={};rels=[];bad_witness=None
    for i in [-1]+sorted(active):
     v=smask if i==-1 else sample[i];comb={i}
     while v:
      k=v.bit_length()-1
      if k in basis: b,c=basis[k];v^=b;comb^=c
      else:basis[k]=(v,comb);break
     if not v:
      vv=0
      for j in comb:vv^=mask if j==-1 else full[j]
      if vv:
       bad_witness=(vv&-vv).bit_length()-1;break
      rels.append(sorted(comb))
    if bad_witness is None:break
    for f,s in [states]+stack:
     for j in range(len(f)):s[j]|=((f[j]>>bad_witness)&1)<<sample_count
    sample_count+=1;smask=(1<<sample_count)-1
   record=dict(line=ix,gate=line,count=n,rank=len(basis)-1,relations=rels)
   results.append(record)
   if len(basis)-1<best:
    best=len(basis)-1;print('rank',best,'line',ix,'relations',rels[:4],flush=True)
  if op=='PUSH_CONDITION':stack.append([q[:] for q in states])
  elif op=='POP_CONDITION':
   saved=stack.pop();assert saved==states,ix
  elif op in ['R','HMR']:
   for q in states:q[qq[0]]=0
  elif op=='X':
   full[qq[0]]^=mask;sample[qq[0]]^=smask
  elif op=='CX':
   for q in states:q[qq[1]]^=q[qq[0]]
  elif op=='CCX':
   for q in states:q[qq[2]]^=q[qq[0]]&q[qq[1]]
  elif op=='SWAP':
   for q in states:q[qq[0]],q[qq[1]]=q[qq[1]],q[qq[0]]
  elif op=='CSWAP':
   for q in states:
    a,b,c=qq;d=q[a]&(q[b]^q[c]);q[b]^=d;q[c]^=d
  if op=='HMR':active.remove(qq[0])
  last_count=len(active)
 Path(outpath).write_text(json.dumps(dict(source=path,verified_domain=N,checkpoints=results),indent=2))
 print('SUMMARY',len(results),'noaffine',sum(not r['relations'] for r in results),'minrank',best,flush=True)
if __name__=='__main__':run(*sys.argv[1:])
