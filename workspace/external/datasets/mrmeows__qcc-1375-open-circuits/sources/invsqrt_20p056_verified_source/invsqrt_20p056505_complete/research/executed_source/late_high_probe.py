from pathlib import Path
import json,sys,re,pickle,itertools,time
import numpy as np
R=Path('/mnt/data/plateau_break');B=R/'recovered/invsqrt_20.032119x_verified/invsqrt_20.032119x_verified';L=(B/'invsqrt.kmx').read_text().splitlines();sys.path.insert(0,str(R));
N=3133452;full=(1<<N)-1;x=np.arange(1,N+1,dtype=np.uint64);t=21-(np.frexp(x)[1]-1);e=(t//2).astype(np.uint64);a=(((x<<t.astype(np.uint64))>>14)&127)|((t.astype(np.uint64)&1)<<7);H=np.array(json.loads((B/'data/high_table.json').read_text())['values'],np.uint64)[a]+128
pack=lambda v:int.from_bytes(np.packbits(v.astype(np.uint8),bitorder='little').tobytes(),'little')
unpack=lambda v:np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
state=[pack((x>>j)&1)for j in range(22)]+[0]*41;qs=lambda l:list(map(int,re.findall(r'\bq(\d+)\b',l)));stack=[];rotcount=0;snap={}
for i,l in enumerate(L):
 p=l.split();op=p[0]if p else'';q=qs(l)
 if op=='Z_POW':
  from fractions import Fraction
  if (Fraction(p[2])*4).denominator!=1:
   if rotcount in [0,14,15,16,25,35,40]:snap[rotcount]=(i,state.copy())
   rotcount+=1
 if op=='PUSH_CONDITION':stack.append(state.copy())
 elif op=='POP_CONDITION':assert state==stack.pop()
 elif op=='X':state[q[0]]^=full
 elif op=='CX':state[q[1]]^=state[q[0]]
 elif op=='CCX':state[q[2]]^=state[q[0]]&state[q[1]]
 elif op=='SWAP':state[q[0]],state[q[1]]=state[q[1]],state[q[0]]
 elif op=='CSWAP':v=state[q[0]]&(state[q[1]]^state[q[2]]);state[q[1]]^=v;state[q[2]]^=v
 elif op=='HMR':state[q[0]]=0
 elif op=='R':assert not state[q[0]]
 if rotcount>40:break
pickle.dump(snap,open(R/'new_late_snapshots.pkl','wb'))
exec((R/'delta_synthesis.py').read_text().split('def reduce')[1].split('rng=')[0].join(['def reduce','']))
ix=np.unique(np.r_[np.arange(2048),np.random.default_rng(1348).integers(0,N,4096)]);mask=(1<<len(ix))-1;targets={**{f'a{j}':pack((a>>j)&1)for j in range(8)},**{f'H{j}':pack((H>>j)&1)for j in range(8)},**{f'e{j}':pack((e>>j)&1)for j in range(4)}}
report=[]
for rot,(at,st) in snap.items():
 vals=[pack(unpack(v)[ix])for v in st];linear={};add(linear,mask,1<<63)
 for q,v in enumerate(vals):add(linear,v,1<<q)
 quad={};terms=[()] + [(q,)for q in range(63)] + list(itertools.combinations(range(63),2))
 for k,term in enumerate(terms):
  v=mask
  for q in term:v&=vals[q]
  add(quad,v,1<<k)
 rec=dict(rotation=rot,line=at,zero_wires=[q for q,v in enumerate(st)if not v],targets={})
 for name,v in targets.items():
  vv=pack(unpack(v)[ix]);rem,c=reduce(vv,linear);item=dict(affine=not bool(rem))
  if not rem:
   pred=full if c>>63&1 else 0
   for q in range(63):
    if c>>q&1:pred^=st[q]
   item.update(affine_full_pass=pred==v,affine_terms=[q for q in range(64)if c>>q&1])
  rem,c=reduce(vv,quad);item['quadratic']=not bool(rem)
  if not rem:
   tt=[terms[k]for k in range(len(terms))if c>>k&1];pred=0
   for term in tt:
    v0=full
    for q in term:v0&=st[q]
    pred^=v0
   item.update(quadratic_full_pass=pred==v,AND_count=sum(len(t)==2 for t in tt),terms=tt)
  rec['targets'][name]=item
 report.append(rec);print(json.dumps({**rec,'targets':{k:{a:b for a,b in v.items()if a not in('terms','affine_terms')}for k,v in rec['targets'].items()}},indent=1),flush=True)
(R/'late_high_probe.json').write_text(json.dumps(report,indent=2))
