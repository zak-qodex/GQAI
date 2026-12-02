from pathlib import Path
import re,json,itertools,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
import optimize_memory as M
p=Path(__file__).resolve().parent
def analyze(input,cap):
 input=Path(input); L=input.read_text().splitlines();cap=int(cap)
 live=M.live_count(L);tails=[]
 for i in range(len(L)-5):
  if not (L[i].startswith('R q') and L[i+1].startswith('CCX ') and L[i+2].startswith('CCX ')):continue
  d=M.qs(L[i])[0];a,b,d2=M.qs(L[i+1]);d3,t,u=M.qs(L[i+2])
  if d==d2==d3 and L[i+3]==f'CX q{d} q{t}' and L[i+4].startswith(f'HMR q{d} ') and L[i+5].startswith(f'CZ q{a} q{b} if b') and max(live[i:i+6])>cap:
   tails.append(dict(start=i,stop=i+6,a=a,b=b,d=d,t=t,u=u))
 print('tails',len(tails),flush=True)
 N=3133452;mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);rx=np.r_[np.arange(1,65,dtype=np.uint32),np.random.default_rng(7262).integers(1,N+1,size=768,dtype=np.uint32)];smask=(1<<len(rx))-1
 nq=1+max(map(int,M.QRE.findall('\n'.join(L))));q=[0]*nq;sq=[0]*nq
 for i in range(22):
  q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little');sq[i]=int.from_bytes(np.packbits(((rx>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 start={t['start']:t for t in tails};stop={t['stop']:t for t in tails};stack=[]
 
 def solve(q,sq,target,exclude):
  ids=[i for i in range(nq) if i not in exclude];basis={}
  for i,v in [(-1,smask)]+[(i,sq[i]) for i in ids]:
   comb=1<<(nq if i==-1 else i)
   while v:
    k=v.bit_length()-1
    if k not in basis:basis[k]=(v,comb);break
    b,c=basis[k];v^=b;comb^=c
  def reduce(v):
   comb=0
   for k,(b,c) in sorted(basis.items(),reverse=True):
    if v>>k&1:v^=b;comb^=c
   return v,comb
  rv,rc=reduce(sq[target])
  for ab in [None]+list(itertools.combinations(ids,2)):
   v=0 if ab is None else sq[ab[0]]&sq[ab[1]];r,c=reduce(v)
   if r!=rv:continue
   comb=c^rc; val=(mask if comb>>nq&1 else 0)^(0 if ab is None else q[ab[0]]&q[ab[1]])
   for k in ids:
    if comb>>k&1:val^=q[k]
   if val==q[target]:return dict(product=None if ab is None else [[ab[0]],[ab[1]]],constant=bool(comb>>nq&1),linear=[k for k in ids if comb>>k&1])
  red={(i,j):reduce(sq[i]&sq[j]) for i in ids for j in ids if i<=j}
  def get(i,j):return red[min(i,j),max(i,j)]
  def check(left,right,comb):
   lv=0;rr=0
   for i in left:lv^=q[i]
   for j in right:rr^=q[j]
   val=(lv&rr)^(mask if comb>>nq&1 else 0)
   for k in ids:
    if comb>>k&1:val^=q[k]
   if val==q[target]:return dict(product=[list(left),list(right)],constant=bool(comb>>nq&1),linear=[k for k in ids if comb>>k&1])
  for left in [(i,) for i in ids]+list(itertools.combinations(ids,2)):
   seen={}
   for j in ids:
    r=c=0
    for i in left:
     rr,cc=get(i,j);r^=rr;c^=cc
    if (rv^r) in seen:
     k,ck=seen[rv^r]
     if set(left).isdisjoint([j,k]):
      answer=check(left,[j,k],rc^c^ck)
      if answer:return answer
    seen[r]=(j,c)
  return None
 
 for i,line in enumerate(L):
  if i in start:
   tail=start[i];tail['old']=solve(q,sq,tail['u'],[tail['u'],tail['d']]);print('old',tail,flush=True)
  if i in stop:
   tail=stop[i];tail['new']=solve(q,sq,tail['u'],[tail['u'],tail['d']]);print('new',tail,flush=True)
  op=line.split()[0] if line.split() else '';v=M.qs(line)
  if op=='PUSH_CONDITION':stack.append((q[:],sq[:]))
  elif op=='POP_CONDITION':
   old,olds=stack.pop();assert old==q and olds==sq
  elif op in ['R','HMR']:q[v[0]]=sq[v[0]]=0
  elif op=='X':q[v[0]]^=mask;sq[v[0]]^=smask
  elif op=='CX':q[v[1]]^=q[v[0]];sq[v[1]]^=sq[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]];sq[v[2]]^=sq[v[0]]&sq[v[1]]
  elif op=='CSWAP':
   c,a,b=v;d=q[c]&(q[a]^q[b]);sd=sq[c]&(sq[a]^sq[b]);q[a]^=d;q[b]^=d;sq[a]^=sd;sq[b]^=sd
  elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]];sq[v[0]],sq[v[1]]=sq[v[1]],sq[v[0]]
 return dict(input=str(input),tails=tails)

def parity_compute(product):
 if product is None:return []
 return [f'CX q{x} q{side[0]}' for side in product for x in side[1:]]

def phase_erase(target,expr,bit):
 out=[f'HMR q{target} b{bit}',f'PUSH_CONDITION if b{bit}']
 if expr['constant']:out.append('NEG')
 out.extend(f'Z q{x}' for x in expr['linear'])
 g=parity_compute(expr['product']);out+=g
 if expr['product']:out.append(f'CZ q{expr["product"][0][0]} q{expr["product"][1][0]}')
 out+=list(reversed(g));out.append('POP_CONDITION')
 return out

def prepare(target,expr):
 out=[f'X q{target}'] if expr['constant'] else []
 out.extend(f'CX q{x} q{target}' for x in expr['linear'])
 g=parity_compute(expr['product']);out+=g
 if expr['product']:out.append(f'CCX q{expr["product"][0][0]} q{expr["product"][1][0]} q{target}')
 out+=list(reversed(g));return out

def transform(L,report):
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))));starts={t['start']:t for t in report['tails'] if t['old'] is not None and t['new'] is not None}
 def support(target,expr):
  return {target}|set(expr['linear'])|set(q for side in (expr['product'] or []) for q in side)
 inserts={};changed=[]
 for t in starts.values():
  oldsupport=support(t['u'],t['old']);newsupport=support(t['u'],t['new'])
  lo=t['start'];hi=t['stop']
  while lo>23:
   line=L[lo-1]
   if line.startswith(('PUSH_CONDITION','POP_CONDITION')) or oldsupport.intersection(M.qs(line)):break
   lo-=1
  while hi<len(L):
   line=L[hi]
   if line.startswith(('PUSH_CONDITION','POP_CONDITION')) or newsupport.intersection(M.qs(line)):break
   hi+=1
  inserts.setdefault(lo,[]).extend(phase_erase(t['u'],t['old'],bit))
  inserts.setdefault(hi,[]).extend(prepare(t['u'],t['new']))
  t['erase_at']=lo;t['restore_at']=hi;changed.append(t)
 # No insertion may be swallowed by another replacement.
 for at in inserts:
  assert not any(t['start']<at<t['stop'] for t in starts.values()),at
 out=[];i=0
 while i<len(L):
  out+=inserts.get(i,[])
  if i in starts:
   t=starts[i];out.append(f'CCX q{t["a"]} q{t["b"]} q{t["t"]}');i=t['stop']
  else:out.append(L[i]);i+=1
 out+=inserts.get(len(L),[])
 out,Q=M.recolor(out)
 return out,dict(Q=Q,changed=changed,extra_toffolis=sum((1 if t['new']['product'] else 0)-1 for t in changed))

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=76);a=ap.parse_args()
 report=analyze(a.input,a.cap);L=Path(a.input).read_text().splitlines();out,meta=transform(L,report)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(meta,indent=2))
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('DONE',len(meta['changed']),'Q',meta['Q'],'Toff',c.operation_statistics().num_toffoli_like,'extraT',meta['extra_toffolis'],flush=True)
