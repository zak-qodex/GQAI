"""Search compact AND-parity feature maps for exact arbitrary 8-bit phases.

All 256 addresses are represented by exact Python integer truth vectors.
Each feature is one product of affine parities of preceding features. The
phase may then be synthesized solely from Z/CZ on the feature register.
"""
from pathlib import Path
import argparse,json,random,time
N=256;MASK=(1<<N)-1
INPUTS=[sum(1<<x for x in range(N) if (x>>j)&1) for j in range(8)]
def reduce(v,basis):
 while v:
  k=v.bit_length()-1
  if k in basis:v^=basis[k]
  else:return v
 return 0
def insert(v,basis):
 v=reduce(v,basis)
 if v:basis[v.bit_length()-1]=v;return 1
 return 0
def quad_basis(fs):
 d={};insert(MASK,d)
 for i,x in enumerate(fs):
  insert(x,d)
  for y in fs[:i]:insert(x&y,d)
 return d
def parity(fs,mask):
 v=0
 while mask:
  k=(mask&-mask).bit_length()-1;v^=fs[k];mask&=mask-1
 return v
def score(g,fs,b):
 extra={}
 for x in fs:
  z=reduce(g&x,b);insert(z,extra)
 return len(extra),extra

def trial(seed,candidates,max_and,beam=1):
 rng=random.Random(seed);fs=INPUTS.copy();nodes=[];b=quad_basis(fs);ranks=[len(b)];tic=time.monotonic()
 for j in range(max_and):
  best=None;k=len(fs);limit=candidates
  pairs=[]
  # Sparse and dense parities are both free to prepare reversibly.
  for c in range(limit):
   if c%4==0:
    a=(1<<rng.randrange(k))^(1<<rng.randrange(k));bb=(1<<rng.randrange(k))^(1<<rng.randrange(k))
   elif c%4==1:
    a=1<<rng.randrange(k);bb=rng.randrange(1,1<<k)
   else:a=rng.randrange(1,1<<k);bb=rng.randrange(1,1<<k)
   if not a or not bb or a==bb:continue
   va,vb=parity(fs,a),parity(fs,bb);g=va&vb
   gain,ex=score(g,fs,b)
   if best is None or gain>best[0]:best=(gain,a,bb,g,ex)
   # Proven generic upper bound k-2, and total truthspace at most256.
   if best[0]>=min(k-2,N-len(b)):break
  gain,a,bb,g,ex=best
  nodes.append([a,bb]);fs.append(g)
  for z in ex.values():insert(z,b)
  ranks.append(len(b));print('STEP',seed,j+1,'rank',len(b),'gain',gain,'sampled',c+1,'seconds',round(time.monotonic()-tic,3),flush=True)
  if len(b)==256:break
 return dict(seed=seed,AND=len(nodes),rank=len(b),ranks=ranks,nodes=nodes,truths=[hex(v)for v in fs],seconds=time.monotonic()-tic)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--trials',type=int,default=20);ap.add_argument('--candidates',type=int,default=2000);ap.add_argument('--max-and',type=int,default=22);ap.add_argument('--seed',type=int,default=271001);ap.add_argument('--out',type=Path,default=Path(__file__).with_name('universal_quadratic_basis.json'));a=ap.parse_args();best=None
 for j in range(a.trials):
  d=trial(a.seed+j,a.candidates,a.max_and)
  key=(d['rank']!=256,d['AND'] if d['rank']==256 else -d['rank'])
  if best is None or key<best[0]:best=(key,d);a.out.write_text(json.dumps(d,indent=2)+'\n');print('BEST',d['AND'],d['rank'],d['seed'],flush=True)
  if d['rank']==256 and d['AND']<=17:break
if __name__=='__main__':main()
