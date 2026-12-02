#!/usr/bin/env python3
"""Certify and cache repeated Boolean AND products in spare circuit workspace.

All identity checks cover every legal integer x, not a sampled subset.
Caching uses a single CCX into clean scratch, Clifford copies at each use,
and HMR plus a CZ phase repair after the final use. No measured input value
is used as a classical control. Linear-program selection respects a chosen
peak-qubit cap and never changes rotations or mathematical approximation.
"""
from pathlib import Path
from collections import defaultdict
import re,json,argparse,hashlib
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
import optimize_memory as O

QRE=re.compile(r'\bq(\d+)\b');BRE=re.compile(r'\bb(\d+)\b')

def analyze(L,N):
 maxq=max(map(int,QRE.findall('\n'.join(L))));mask=(1<<N)-1
 x=np.arange(1,N+1,dtype=np.uint32);q=[0]*(maxq+1)
 for i in range(22):q[i]=int.from_bytes(np.packbits(((x>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 initial=q[:];seen={};groups=defaultdict(list);stack=[];contexts=[]
 for pos,line in enumerate(L):
  op=line.split()[0];a=list(map(int,QRE.findall(line)));contexts.append(tuple(s[0] for s in stack))
  if op=='PUSH_CONDITION':stack.append((pos,q[:]))
  elif op=='POP_CONDITION':
   entry,old=stack.pop();assert old==q,('non-phase-only conditional block',entry,pos)
  elif op=='X':q[a[0]]^=mask
  elif op=='CX':q[a[1]]^=q[a[0]]
  elif op=='CSWAP':
   c,s,t=a;d=(q[s]^q[t])&q[c];q[s]^=d;q[t]^=d
  elif op=='SWAP':q[a[0]],q[a[1]]=q[a[1]],q[a[0]]
  elif op=='CCX':
   c,d,t=a;f=q[c]&q[d]
   if f not in [0,mask]:
    h=hash(f)
    if h in seen:assert seen[h]==f,'hash collision'
    else:seen[h]=f
    groups[h].append(dict(line=pos,controls=[c,d],target=t,depth=len(stack),zero_target=q[t]==0))
   q[t]^=f
  elif op in ['R','HMR']:
   if op=='R':assert not q[a[0]],('unclean reset',pos)
   q[a[0]]=0
 assert not stack and q==initial,'basis restoration failed'
 return list(groups.values()),contexts,maxq

def choose(L,groups,contexts,cap):
 count=O.live_count(L);cs=[]
 for g in groups:
  for a,b in zip(g,g[1:]):
   s,e=a['line'],b['line']
   if contexts[s]!=contexts[e]:continue
   if max(count[s:e+1])>=cap:continue
   cs.append(dict(s=s,e=e,weight=2**-a['depth'],first=a,last=b))
 if not cs:return []
 points=sorted(set([c['s'] for c in cs]+[c['e'] for c in cs]+[i for i in range(1,len(count)) if count[i]!=count[i-1]]))
 rows=[];limits=[];seen_rows=set()
 for i in points:
  inds=tuple(j for j,c in enumerate(cs) if c['s']<=i<=c['e'])
  if not inds:continue
  key=(inds,cap-count[i])
  if key in seen_rows:continue
  seen_rows.add(key);row=np.zeros(len(cs));row[list(inds)]=1;rows.append(row);limits.append(cap-count[i])
 for i in set(c['s'] for c in cs)|set(c['e'] for c in cs):
  inds=[j for j,c in enumerate(cs) if i in [c['s'],c['e']]]
  if len(inds)>1:
   row=np.zeros(len(cs));row[inds]=1;rows.append(row);limits.append(1)
 r=milp(-np.array([c['weight'] for c in cs]),integrality=np.ones(len(cs)),bounds=Bounds(0,1),constraints=LinearConstraint(csc_matrix(rows),-np.inf,np.array(limits)),options={'time_limit':30})
 assert r.x is not None,r
 return [c for c,v in zip(cs,r.x) if v>.5]

def transform(L,selected,maxq):
 start={c['s']:c for c in selected};end={c['e']:c for c in selected}
 bs=list(map(int,BRE.findall('\n'.join(L))));fresh_b=1+max(bs,default=-1)
 out=[];free=[];nextq=maxq+1
 for i,l in enumerate(L):
  if i in start:
   c=start[i];temp=free.pop() if free else nextq
   if temp==nextq:nextq+=1
   c['temp']=temp;a,d,t=O.qs(l)
   out.extend([f'R q{temp}',f'CCX q{a} q{d} q{temp}',f'CX q{temp} q{t}'])
  elif i in end:
   c=end[i];temp=c['temp'];a,d,t=O.qs(l)
   out.extend([f'CX q{temp} q{t}',f'HMR q{temp} b{fresh_b}',f'CZ q{a} q{d} if b{fresh_b}']);fresh_b+=1;free.append(temp)
  else:out.append(l)
 return O.recolor(out)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=78);ap.add_argument('--max-x',type=int,default=3133452);args=ap.parse_args()
 src=Path(args.input).read_text();L=src.splitlines();groups,contexts,maxq=analyze(L,args.max_x)
 selected=choose(L,groups,contexts,args.cap);out,Q=transform(L,selected,maxq)
 Path(args.output).write_text('\n'.join(out)+'\n')
 report=dict(source_sha256=hashlib.sha256(src.encode()).hexdigest(),verified_legal_inputs=args.max_x,Q=Q,expected_mean_toffoli_savings=sum(c['weight'] for c in selected),cache_count=len(selected),selected=selected)
 Path(args.output+'.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k!='selected'})
 import kickmix as km
 c=km.Circuit.from_file(args.output);c.to_file(str(Path(args.output).with_suffix('.kmb')),format='kmb');print('ops',len(c),'Q',c.num_qubits,'staticToff',c.operation_statistics().num_toffoli_like)
if __name__=='__main__':main()
