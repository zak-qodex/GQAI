from pathlib import Path
import numpy as np, re,json,time
root=Path(__file__).resolve().parents[1];source=root/'inputs/round14/invsqrt.kmx'
lines=source.read_text().splitlines();rng=np.random.default_rng(1487)
xs=np.unique(np.r_[np.arange(1,1025),rng.integers(1,3133453,3072),np.arange(3133200,3133453)]).astype(np.uint64)
n=len(xs); mask=(1<<n)-1
s=[int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little') for i in range(22)]+[0]*41
qs=lambda l:list(map(int,re.findall(r'\bq(\d+)\b',l)))
def rank(s):
 b={};deps=[]
 for i,v in [(-1,mask)]+list(enumerate(s)):
  c=1 if i<0 else 1<<(i+1)
  while v:
   p=v.bit_length()-1
   if p not in b:b[p]=(v,c);break
   bv,bc=b[p];v^=bv;c^=bc
  if not v and s[i] if i>=0 else False: deps.append((i,c))
 return len(b)-1,[(i,[j for j in range(-1,63)if c>>(j+1)&1])for i,c in deps]
rows=[];stack=[];t=time.monotonic();stats={}
for i,l in enumerate(lines):
 p=l.split();op=p[0] if p else '';q=qs(l)
 if op=='PUSH_CONDITION':stack.append(s.copy())
 elif op=='POP_CONDITION':assert stack.pop()==s
 elif op=='X':s[q[0]]^=mask
 elif op=='CX':s[q[1]]^=s[q[0]]
 elif op=='CCX':s[q[2]]^=s[q[0]]&s[q[1]]
 elif op=='CSWAP':v=s[q[0]]&(s[q[1]]^s[q[2]]);s[q[1]]^=v;s[q[2]]^=v
 elif op=='SWAP':s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
 elif op in ['HMR','R']:s[q[0]]=0
 if op in ['CCX','CSWAP','HMR','Z_POW']:
  r,d=rank(s);rows.append({'i':i,'op':op,'rank':r,'nonzero':sum(bool(v)for v in s),'dependencies':d,'conditional':bool(stack)})
  stats[r]=stats.get(r,0)+1
out={'sample_inputs':n,'source':str(source),'max_sample_affine_rank':max(r['rank']for r in rows),'histogram':stats,'elapsed':time.monotonic()-t,'records':rows}
(root/'rank_profile.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='records'});print('MAX', [r for r in rows if r['rank']==out['max_sample_affine_rank']][:4])
