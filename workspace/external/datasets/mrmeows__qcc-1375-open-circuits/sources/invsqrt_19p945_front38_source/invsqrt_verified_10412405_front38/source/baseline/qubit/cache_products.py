"""Reuse repeated exact Boolean products in existing spare workspace.
The analysis file certifies equality over the entire legal input domain.
"""
from pathlib import Path
import json,re,argparse
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
import optimize_memory as O
p=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser();ap.add_argument('--cap',type=int,default=78);args=ap.parse_args()
L=(p/'gate'/'dirty_complement.kmx').read_text().splitlines();groups=json.loads((p/'qubit'/'repeated_products.json').read_text())
contexts=[];stack=[]
for i,l in enumerate(L):
 contexts.append(tuple(stack))
 if l.startswith('PUSH_CONDITION'):stack.append(i)
 elif l.startswith('POP_CONDITION'):stack.pop()
count=O.live_count(L);cs=[]
for g in groups:
 for a,b in zip(g,g[1:]):
  s,e=a['line'],b['line']
  if contexts[s]!=contexts[e]:continue
  if max(count[s:e+1])>=args.cap:continue
  cs.append(dict(s=s,e=e,weight=2**-a['depth'],first=a,last=b))
# Binary interval packing: capacity is the available physical qubit count
# at every instruction, and one source gate participates in at most one cache.
points=sorted(set([c['s'] for c in cs]+[c['e'] for c in cs]+[i for i in range(1,len(count)) if count[i]!=count[i-1]]))
rows=[];limits=[];seen_rows=set()
for i in points:
 inds=tuple(j for j,c in enumerate(cs) if c['s']<=i<=c['e'])
 if not inds:continue
 key=(inds,args.cap-count[i])
 if key in seen_rows:continue
 seen_rows.add(key);row=np.zeros(len(cs))
 row[list(inds)]=1;rows.append(row);limits.append(args.cap-count[i])
for i in set(c['s'] for c in cs)|set(c['e'] for c in cs):
 inds=[j for j,c in enumerate(cs) if i in [c['s'],c['e']]]
 if len(inds)>1:
  row=np.zeros(len(cs));row[inds]=1;rows.append(row);limits.append(1)
r=milp(-np.array([c['weight'] for c in cs]),integrality=np.ones(len(cs)),bounds=Bounds(0,1),constraints=LinearConstraint(csc_matrix(rows),-np.inf,np.array(limits)),options={'time_limit':30})
assert r.x is not None,r
selected=[c for c,v in zip(cs,r.x) if v>.5]
start={c['s']:c for c in selected};end={c['e']:c for c in selected};b=300;out=[];free=[];nextq=78
for i,l in enumerate(L):
 if i in start:
  c=start[i];temp=free.pop() if free else nextq
  if temp==nextq:nextq+=1
  c['temp']=temp;a,d,t=O.qs(l)
  out.extend([f'R q{temp}',f'CCX q{a} q{d} q{temp}',f'CX q{temp} q{t}'])
 elif i in end:
  c=end[i];temp=c['temp'];a,d,t=O.qs(l)
  out.extend([f'CX q{temp} q{t}',f'HMR q{temp} b{b}',f'CZ q{a} q{d} if b{b}']);b+=1;free.append(temp)
 else:out.append(l)
out=O.delay_constant(out);out,Q=O.recolor(out)
name=p/'qubit'/f'cache{args.cap}_milp.kmx';name.write_text('\n'.join(out)+'\n')
report=dict(Q=Q,mean_savings=sum(c['weight'] for c in selected),selected=selected)
name.with_suffix('.json').write_text(json.dumps(report,indent=2));print('Q',Q,'savings',report['mean_savings'],'count',len(selected));print([(c['s'],c['e'],c['weight']) for c in selected])
import kickmix as km
circ=km.Circuit.from_file(name);circ.to_file(name.with_suffix('.kmb'),format='kmb');print('T',circ.operation_statistics().num_toffoli_like)
