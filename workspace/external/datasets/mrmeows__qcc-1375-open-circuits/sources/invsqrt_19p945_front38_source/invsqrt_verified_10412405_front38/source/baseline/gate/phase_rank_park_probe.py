"""Find full-domain-certified affine / one-product parking relations at phase 2."""
from pathlib import Path
import sys,re,json,itertools,time
import numpy as np
p=Path(__file__).resolve().parents[1]
source=Path(sys.argv[1] if len(sys.argv)>1 else p/'gate/both_phases_streamed.kmx')
L=source.read_text().splitlines()
# Match both original and rewritten phase starts.
stop=next(i for i in range(len(L)-2) if L[i:i+3]==['R q72','R q71','CX q49 q71'])
end=next(i for i in range(stop,len(L)) if L[i]=='CSWAP q58 q49 q60')
N=3133452;mask=(1<<N)-1
xs=np.arange(1,N+1,dtype=np.uint32)
sample=np.unique(np.r_[np.arange(1,1025,dtype=np.uint32),*[np.random.default_rng(73+k).integers(1<<k,min(N+1,1<<(k+1)),size=256,dtype=np.uint32) for k in range(10,22)]])
sz=len(sample);smask=(1<<sz)-1
q=[0]*78;sq=[0]*78
for i in range(22):
 q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 sq[i]=int.from_bytes(np.packbits(((sample>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
for ix,line in enumerate(L[:stop]):
 op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
 if op=='X':q[v[0]]^=mask;sq[v[0]]^=smask
 elif op=='CX':q[v[1]]^=q[v[0]];sq[v[1]]^=sq[v[0]]
 elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]];sq[v[2]]^=sq[v[0]]&sq[v[1]]
 elif op=='CSWAP':
  c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
  z=sq[c]&(sq[a]^sq[b]);sq[a]^=z;sq[b]^=z
 elif op in ['R','HMR']:q[v[0]]=sq[v[0]]=0
used=set(int(i) for i in re.findall(r'\bq(\d+)\b','\n'.join(L[stop:end])))
idle=[i for i in range(22,78) if q[i] and i not in used]
print('checkpoint',stop,end,'samples',sz,'idle',idle,flush=True)
active=[i for i in range(78) if q[i]]
piv={};results=[]
def val(comb):
 r=mask if comb>>78&1 else 0
 for i in range(78):
  if comb>>i&1:r^=q[i]
 return r
for i,f in [(78,smask)]+[(i,sq[i]) for i in active]:
 comb=1<<i
 while f:
  k=f.bit_length()-1
  if k in piv:
   b,c=piv[k];f^=b;comb^=c
  else:piv[k]=(f,comb);break
 if not f and any(comb>>j&1 for j in idle):
  if val(comb)==0:
   results.append({'type':'affine','combo':[j for j in range(79) if comb>>j&1]})
   print(results[-1],flush=True)
print('rank',len(piv),'active',len(active),flush=True)
for a,b in itertools.combinations(active,2):
 f=sq[a]&sq[b];comb=0
 while f:
  k=f.bit_length()-1
  if k not in piv:break
  v,c=piv[k];f^=v;comb^=c
 if f:continue
 ts=[j for j in idle if j not in [a,b] and comb>>j&1]
 if ts and val(comb)==(q[a]&q[b]):
  result={'type':'and','controls':[a,b],'combo':[j for j in range(79) if comb>>j&1],'parkable_targets':ts}
  results.append(result);print(result,flush=True)
Path(str(source)+'.extra_idle_relations.json').write_text(json.dumps({'start':stop,'stop':end,'idle':idle,'relations':results},indent=2))
# Search products of two affine two-wire parities. In the quotient by the
# available linear span, U*(c XOR d) vanishes iff U*c and U*d coincide.
def reduce_sample(f):
 combo=0
 while f:
  k=f.bit_length()-1
  if k not in piv:break
  v,c=piv[k];f^=v;combo^=c
 return f,combo
products={}
for a in active:
 for b in active:
  if a<=b:products[a,b]=reduce_sample(sq[a]&sq[b])
def prod(a,b):return products[min(a,b),max(a,b)]
newtargets=set();checks=0;added=[]
for a,b in itertools.combinations(active,2):
 seen={}
 for c in active:
  r1,c1=prod(a,c);r2,c2=prod(b,c);r,co=r1^r2,c1^c2
  candidates=[]
  if r==0:candidates.append((None,co))
  if r in seen:
   d,dc=seen[r];candidates.append((d,co^dc))
  else:seen[r]=(c,co)
  for d,comb in candidates:
   controls=[a,b,c]+([] if d is None else [d])
   ts=[j for j in idle if j not in controls and comb>>j&1]
   if not ts or set(ts)<=newtargets:continue
   checks+=1
   f=(q[a]^q[b])&(q[c]^(q[d] if d is not None else 0))
   if val(comb)!=f:continue
   item={'type':'parity_and','left':[a,b],'right':[c]+([] if d is None else [d]),'combo':[j for j in range(79) if comb>>j&1],'parkable_targets':ts}
   added.append(item);newtargets.update(ts);print(item,flush=True)
print('paritychecks',checks,'newtargets',sorted(newtargets),flush=True)
results+=added
Path(str(source)+'.extra_idle_relations.json').write_text(json.dumps({'start':stop,'stop':end,'idle':idle,'relations':results},indent=2))

# Seek low-weight sums of two physical products modulo the linear span.
new=[];seen={};known={48,63};proofchecks=0
for (a,b),(r,c) in products.items():
 if a==b:continue
 for aa,bb,cc in seen.get(r,[]):
  combo=c^cc;ctrl={a,b,aa,bb}
  ts=[t for t in idle if t not in ctrl and t not in known and combo>>t&1]
  if not ts:continue
  proofchecks+=1
  if val(combo)!=((q[a]&q[b])^(q[aa]&q[bb])):continue
  item={'type':'two_products','products':[[a,b],[aa,bb]],'combo':[j for j in range(79) if combo>>j&1],'parkable_targets':ts}
  new.append(item);known.update(ts);print(item,flush=True)
 seen.setdefault(r,[]).append((a,b,c))
print('two_product_newtargets',sorted(known-{48,63}),'proofchecks',proofchecks,flush=True)
Path(str(source)+'.extra_idle_relations.json').write_text(json.dumps({'start':stop,'stop':end,'idle':idle,'relations':results+new},indent=2))

# Bounded higher-rank quadratic parking search. Each rank-two piece is one
# AND of affine controls, so a rank<=40 quadratic needs <=20 Toffolis.
def matrix_rank(mat):
 basis={}
 for v in mat:
  while v:
   k=v.bit_length()-1
   if k in basis:v^=basis[k]
   else:basis[k]=v;break
 return len(basis)
def expand_solution(pm,lc,pairs):
 terms=set()
 for k,(a,b) in enumerate(pairs):
  if pm>>k&1:terms.symmetric_difference_update({(a,b)})
 # Substitute the already-parked 48/63 using their certified identities.
 if lc>>63&1:
  lc^=(1<<63)|(1<<78)|(1<<2)|(1<<44);terms.symmetric_difference_update({(2,44)})
 if lc>>48&1:
  lc^=(1<<48)|(1<<78)
  terms.symmetric_difference_update({(19,20),(19,73),(20,73)})
 return terms,lc
for target in [47,46,70,77,45,74,36,35,34]:
 pairs=[(a,b) for a,b in products if a!=b and target not in [a,b] and not ({a,b}&{48,63})]
 rb={};solution=None
 for k,(a,b) in enumerate(pairs):
  r,lc=products[a,b];v=(r<<1)|((lc>>target)&1);pm=1<<k
  while v>1:
   lead=v.bit_length()-1
   if lead in rb:
    vv,pp,ll=rb[lead];v^=vv;pm^=pp;lc^=ll
   else:rb[lead]=(v,pm,lc);break
  if v==1:
   terms,lin=expand_solution(pm,lc,pairs)
   mat=[0]*78
   for aa,bb in terms:mat[aa]^=1<<bb;mat[bb]^=1<<aa
   rk=matrix_rank(mat)
   print('quadratic_candidate',target,'rank',rk,'products',len(terms),'basis',len(rb),flush=True)
   if rk<=40:
    vv=0
    for aa,bb in terms:vv^=q[aa]&q[bb]
    if vv==val(lin):
     solution={'target':target,'products':[list(z) for z in sorted(terms)],'linear':[j for j in range(79) if lin>>j&1],'quadratic_rank':rk,'toffolis':rk//2,'verified_inputs':N}
     print('CERTIFIED_QUADRATIC',json.dumps(solution),flush=True);break
   # Keep the affine target bit out of the residual basis, to find another
   # candidate on the next product without collapsing every later solve.
 if solution:
  Path(str(source)+'.quadratic_park.json').write_text(json.dumps(solution,indent=2));break
