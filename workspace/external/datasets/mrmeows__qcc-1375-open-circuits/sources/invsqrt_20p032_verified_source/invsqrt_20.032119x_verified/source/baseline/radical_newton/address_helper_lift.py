"""Bounded rank/AND-count study for eight-address input parking.
Three quadratic parity-product helpers in vacant input slots lift the inverse
address map to degree3/4 in the untouched20-bit coefficient word.
"""
from pathlib import Path
import sys,json,itertools,random,time
sys.path[:0]=['radical_phase','qubit']
from address_quadratic import add,reduce,matrix,rank,factor
from address_probe import LW
T=json.loads(Path('qubit/tables.json').read_text());V={q:sum(int(x)<<i for i,x in enumerate(T[str(q)]['values'])) for q in LW}
for i in range(8):V[14+i]=sum(1<<a for a in range(256) if a>>i&1)
MASK=(1<<256)-1

def parity(keys):
 v=0
 for q in keys:v^=V[q]
 return v

def make_basis(variables):
 n=len(variables);lin={};add(lin,MASK,1<<n)
 for i,q in enumerate(variables):add(lin,V[q],1<<i)
 assert len(lin)==n+1
 pairs=list(itertools.combinations(range(n),2));quad={};kernels=[]
 for k,(i,j) in enumerate(pairs):
  v,_=reduce(lin,V[variables[i]]&V[variables[j]]);v,co=add(quad,v,1<<k)
  if not v:kernels.append(co)
 return lin,pairs,quad,kernels

def solve(variables,targets,attempts=3000,seed=142):
 lin,pairs,quad,kernels=make_basis(variables);n=len(variables);rng=random.Random(seed);kr=[matrix(k,pairs,n) for k in kernels]
 out=[]
 for target in targets:
  v,_=reduce(lin,V[target]);v,pm=reduce(quad,v)
  if v:out.append({'target':target,'quadratic':False});continue
  best=pm;bestrows=matrix(pm,pairs,n);br=rank(bestrows);cur=best;rows=bestrows[:]
  for trial in range(attempts):
   k=rng.randrange(len(kernels));cur^=kernels[k];rows=[a^b for a,b in zip(rows,kr[k])];r=rank(rows)
   if r<br:best,bestrows,br=cur,rows[:],r
   if trial%50==49:cur,rows=best,bestrows[:]
  products,diag=factor(best,pairs,n);residual=V[target]
  for k,(i,j) in enumerate(pairs):
   if best>>k&1:residual^=V[variables[i]]&V[variables[j]]
  rem,linear=reduce(lin,residual);assert not rem;linear^=diag
  terms=[];check=MASK if linear>>n&1 else 0
  for i,q in enumerate(variables):
   if linear>>i&1:check^=V[q]
  for a,b in products:
   aa=[q for i,q in enumerate(variables) if a>>i&1];bb=[q for i,q in enumerate(variables) if b>>i&1];check^=parity(aa)&parity(bb);terms.append([aa,bb])
  assert check==V[target]
  out.append({'target':target,'products':terms,'linear':[q for i,q in enumerate(variables) if linear>>i&1],'constant':bool(linear>>n&1),'toffolis':len(terms),'rank':br})
 return {'variables':variables,'feature_rank':len(lin)+len(quad),'linear_rank':len(lin),'nullity':len(kernels),'relations':out}

rng=random.Random(9268);helpers=[];best=0;t0=time.time()
for trial in range(100):
 helpers=[]
 for i in range(3):
  a=[q for q in LW if rng.getrandbits(1)];b=[q for q in LW if rng.getrandbits(1)];V[1000+i]=parity(a)&parity(b);helpers.append({'target':1000+i,'left':a,'right':b})
 variables=LW+[1000,1001,1002];lin,pairs,quad,kernels=make_basis(variables);r=len(lin)+len(quad)
 if r>best:best=r;print('helpertrial',trial,'rank',r,'seconds',time.time()-t0,flush=True)
 if r==256:break
result={'helpers':helpers,'helper_toffolis':3,'helper_trial':trial,'lifted_rank':r,'verified_addresses':256}
# First restore five inputs while three input slots hold helper bits.
result['stage1']=solve(variables,list(range(17,22)),attempts=4000,seed=9269);print('stage1',[r.get('toffolis') for r in result['stage1']['relations']],flush=True)
# HMRerase all helpers; freeCZ parityproduct repairs use the untouched Lword.
result['stage2']=solve(LW+list(range(17,22)),[14,15,16],attempts=4000,seed=9270);print('stage2 rank',result['stage2']['feature_rank'],[r.get('toffolis') for r in result['stage2']['relations']],flush=True)
result['total_toffolis']=3+sum(r.get('toffolis',9999) for s in ['stage1','stage2'] for r in result[s]['relations']);result['seconds']=time.time()-t0
Path('radical_newton/address_helper_lift.json').write_text(json.dumps(result,indent=2));print('RESULT totalT',result['total_toffolis'],'seconds',result['seconds'],flush=True)
