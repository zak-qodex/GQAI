"""Factor a shared exact quadratic decoder in an invertible output frame.

Shared parity products are added to several output wires by CNOT conjugation,
so they need one Toffoli and no additional clean temporary.
"""
from pathlib import Path
import argparse,itertools,json,random,sys,time
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
import address_quadratic as A
from address_probe import LW
OUT=ROOT/'round4_root'; MASK=(1<<256)-1

def nullspace(rows,n):
 b={}
 for row in rows:A.add(b,row,0)
 result=[]
 for i in range(n):
  if i in b:continue
  x=1<<i
  for j,(row,_) in sorted(b.items()):
   if (row&x).bit_count()&1:x|=1<<j
  assert all(not((r&x).bit_count()&1) for r in rows)
  result.append(x)
 return result

def solve(rows,bits,n):
 b={}
 for row,rhs in zip(rows,bits):
  v,co=A.add(b,row,int(rhs))
  if not v and co:return None
 x=0
 for p,(row,rhs) in sorted(b.items()):
  if ((row&x).bit_count()&1)^rhs:x|=1<<p
 return x

def wedge(u,v,n):return [(v if u>>i&1 else 0)^(u if v>>i&1 else 0) for i in range(n)]
def pmask(mat,pairs):return sum(((mat[i]>>j)&1)<<k for k,(i,j) in enumerate(pairs))

def shared_factor(mats,n,rng,wide=False,neutral=False):
 mats=[m[:] for m in mats];products=[]
 while True:
  ranks=[A.rank(m) for m in mats];kernels=[nullspace(m,n) for m in mats];best=None
  eligible=[i for i,r in enumerate(ranks) if r]
  for size in (list(range(len(eligible),1,-1)) if wide else [3,2]):
   for inds in itertools.combinations(eligible,size):
    space=nullspace([v for i in inds for v in kernels[i]],n);d=len(space)
    if d<2:continue
    masks=list(range(1,1<<d)) if d<=4 else [rng.randrange(1,1<<d) for _ in range(20)]
    rng.shuffle(masks)
    for um in masks:
     u=0
     for j,v in enumerate(space):
      if um>>j&1:u^=v
     eq=[]
     for i in inds:
      w=solve(mats[i],[(u>>j)&1 for j in range(n)],n);assert w is not None
      eq.append(sum(((w&v).bit_count()&1)<<j for j,v in enumerate(space)))
     vm=solve(eq,[1]*len(eq),d)
     if vm is None:continue
     v=0
     for j,w in enumerate(space):
      if vm>>j&1:v^=w
     wr=wedge(u,v,n);affected=[i for i in eligible if A.rank([x^y for x,y in zip(mats[i],wr)])==ranks[i]-2]
     assert set(inds)<=set(affected)
     score=(len(affected),-sum(ranks[i] for i in affected),-(u.bit_count()+v.bit_count()))
     if best is None or score>best[0]:best=(score,u,v,wr,affected)
     break
   if best and len(best[-1])>=size:break
  if best is None:break
  _,u,v,wr,affected=best
  if neutral:
   affected=affected[:]
   for i in eligible:
    if i not in affected and rng.getrandbits(1) and A.rank([x^y for x,y in zip(mats[i],wr)])==ranks[i]:affected.append(i)
  products.append((u,v,affected))
  for i in affected:mats[i]=[x^y for x,y in zip(mats[i],wr)]
 pairs=list(itertools.combinations(range(n),2))
 for i,m in enumerate(mats):
  pp,_=A.factor(pmask(m,pairs),pairs,n)
  products += [(u,v,[i]) for u,v in pp]
 return products

def load(wide=False):
 data=json.loads((ROOT/'qubit/tables.json').read_text());V={q:sum(int(v)<<i for i,v in enumerate(data[str(q)]['values'])) for q in LW}
 for j in range(8):V[14+j]=sum(((i>>j)&1)<<i for i in range(256))
 hc=json.loads((ROOT/'radical_newton/address_helper_scratch.json').read_text())
 def parity(keys):
  v=0
  for q in keys:v^=V[q]
  return v
 for h in hc['helpers']:V[h['target']]=parity(h['left'])&parity(h['right'])
 variables=LW+[1000,1001,1002];n=len(variables)
 raw=(OUT/'seq_stage0.result').read_text().splitlines();assert list(map(int,raw[0].split()))[:2]==[23,255]
 choices=[]
 for j,line in enumerate(raw[1:]):
  rank,*mat=map(int,line.split())
  if rank<=16 or wide:choices.append((j+1,list(mat)))
 if wide:
  initial=(OUT/'seq_stage0.txt').read_text().splitlines();nn,kk,tt=map(int,initial[0].split());assert (nn,tt)==(23,255)
  for j,line in enumerate(initial[1+kk:]):choices.append((j+1,list(map(int,line.split()))))
 return V,hc,variables,choices

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--tries',type=int,default=30);ap.add_argument('--output',type=Path,default=OUT/'address_joint.json');ap.add_argument('--wide',action='store_true');ap.add_argument('--neutral',action='store_true');a=ap.parse_args();V,hc,variables,choices=load(a.wide);n=len(variables)
 rng=random.Random(420030);t0=time.time();best=None;trials=[]
 for trial in range(a.tries):
  order=choices[:]
  if trial:rng.shuffle(order)
  else:order.sort(key=lambda p:(p[0].bit_count(),p[0]))
  basis={};selected=[]
  for c,m in order:
   r,_=A.add(basis,c,0)
   if r:selected.append((c,m))
   if len(selected)==8:break
  assert len(selected)==8
  products=shared_factor([m for _,m in selected],n,rng,a.wide,a.neutral)
  trialmeta=dict(trial=trial,toffolis=3+len(products),shared_counts={str(k):sum(len(ts)==k for _,_,ts in products) for k in range(1,9)},seconds=time.time()-t0)
  trials.append(trialmeta);print(json.dumps(trialmeta),flush=True)
  if best is not None and len(products)>=len(best[1]):continue
  best=(selected,products);frame=[c for c,m in selected]
  lin={};A.add(lin,MASK,1<<n)
  for j,q in enumerate(variables):A.add(lin,V[q],1<<j)
  def names(mask):return [q for j,q in enumerate(variables) if mask>>j&1]
  def parity(keys):
   v=0
   for q in keys:v^=V[q]
   return v
  steps=[];joint=[]
  for u,v,targets in products:joint.append(dict(left=names(u),right=names(v),targets=[14+i for i in targets]))
  for i,c in enumerate(frame):
   function=[14+j for j in range(8) if c>>j&1];res=parity(function);pp=[]
   for u,v,targets in products:
    if i not in targets:continue
    left,right=names(u),names(v);res^=parity(left)&parity(right);pp.append([left,right])
   bad,l=A.reduce(lin,res);assert not bad
   steps.append({'relation':dict(target=14+i,function=function,products=pp,linear=names(l),constant=bool(l>>n&1),toffolis=len(pp))})
  rows=frame[:]
  for j in range(8):
   k=next(k for k in range(j,8) if rows[k]>>j&1)
   if k!=j:
    for x,y in [(k,j),(j,k),(k,j)]:rows[y]^=rows[x];steps.append({'cx':[14+x,14+y]})
   for k in range(8):
    if k!=j and rows[k]>>j&1:rows[k]^=rows[j];steps.append({'cx':[14+j,14+k]})
  assert rows==[1<<j for j in range(8)]
  cert=dict(park=list(range(14,22)),helpers=hc['helpers'],decode_steps=steps,joint_products=joint,total_toffolis=3+len(joint),independent_toffolis=3+sum(len(s['relation']['products']) for s in steps if 'relation' in s),verified_addresses=256,output_frame=frame,trial=trial)
  a.output.write_text(json.dumps(cert,indent=2)+'\n')
 a.output.with_suffix('.trials.json').write_text(json.dumps(trials,indent=2)+'\n')
 print('BEST',3+len(best[1]),flush=True)

if __name__=='__main__':main()
