from pathlib import Path
import numpy as np,re,sys,json,time,pickle
R=Path(__file__).resolve().parents[1];B=R/'inputs/round14';L=(B/'invsqrt.kmx').read_text().splitlines();rots=json.loads((R/'phase_rots.json').read_text());positions={r['line']:j for j,r in enumerate(rots)if 3<=j<=18}
N=3133452;xs=np.arange(1,N+1,dtype=np.uint64);MASK=(1<<N)-1
state=[int.from_bytes(np.packbits(((xs>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')for j in range(22)]+[0]*41
qs=lambda s:list(map(int,re.findall(r'\bq(\d+)\b',s)));out=R/'snapshots';out.mkdir(exist_ok=True)
stack=[]
for i,l in enumerate(L):
 if i in positions:pickle.dump(state,open(out/f"s{positions[i]}.pkl",'wb'))
 if i>max(positions):break
 p=l.split();op=p[0]if p else'';q=qs(l)
 if op=='PUSH_CONDITION':stack.append(state.copy())
 elif op=='POP_CONDITION':assert stack.pop()==state
 elif op=='X':state[q[0]]^=MASK
 elif op=='CX':state[q[1]]^=state[q[0]]
 elif op=='CCX':state[q[2]]^=state[q[0]]&state[q[1]]
 elif op=='CSWAP':v=state[q[0]]&(state[q[1]]^state[q[2]]);state[q[1]]^=v;state[q[2]]^=v
 elif op=='SWAP':state[q[0]],state[q[1]]=state[q[1]],state[q[0]]
 elif op in('HMR','R'):state[q[0]]=0
print('SNAPSHOTS_DONE',flush=True)
def pack(a):return int.from_bytes(np.packbits(a.astype(np.uint8),bitorder='little').tobytes(),'little')
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
def reduce(v,b):
 e=0
 while v:
  p=v.bit_length()-1
  if p not in b:return v,e
  bv,be=b[p];v^=bv;e^=be
 return 0,e
def add(b,v,e):
 while v:
  p=v.bit_length()-1
  if p not in b:b[p]=(v,e);return True
  bv,be=b[p];v^=bv;e^=be
 return False
rng=np.random.default_rng(20261026);ix=np.unique(np.r_[np.arange(0,2048),rng.integers(0,N,4096)])
allD={k:np.load(R/f'merged/delta{k}.npy',mmap_mode='r')for k in range(1,9)};results=[]
for j in range(3,18):
 st=pickle.load(open(out/f's{j}.pkl','rb'));dst=rots[j]['wire'];sample=[pack(unpack(v)[ix])for v in st];mask=(1<<len(ix))-1
 # First pick independent affine coordinates, excluding the modified target.
 base={};add(base,mask,1);coords=[]
 for q,v in enumerate(sample):
  if q==dst:continue
  if add(base,v,1<<(q+1)):coords.append(q)
 terms=[()] +[(q,)for q in coords]+[(a,b)for ia,a in enumerate(coords)for b in coords[:ia]]
 basis={}
 for t,term in enumerate(terms):
  v=mask
  for q in term:v&=sample[q]
  add(basis,v,1<<t)
 print('BASIS',j,'affine',len(coords),'quadratic',len(basis),'terms',len(terms),flush=True)
 for k,D in allD.items():
  d=D[:,j]
  if not d.any():continue
  rem,enc=reduce(pack(d[ix]),basis);rec=dict(k=k,rotation=j,affine_coordinates=len(coords),quadratic_dimension=len(basis),sample_count=len(ix),sample_span_pass=not bool(rem))
  if not rem:
   selected=[terms[t]for t in range(len(terms))if enc>>t&1];value=0
   for term in selected:
    v=MASK
    for q in term:v&=st[q]
    value^=v
   target=pack(d);rec['full_domain_exact']=(value==target);rec['mismatches']=(value^target).bit_count();rec['terms']=selected;rec['product_count']=sum(len(t)==2 for t in selected)
  results.append(rec);print('TARGET',rec if not rec.get('full_domain_exact')else{k:v for k,v in rec.items()if k!='terms'},flush=True)
(R/'quadratic_delta_results.json').write_text(json.dumps(results,indent=2))
