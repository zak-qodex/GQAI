"""Full-domain certified nonlinear cancellation through Clifford frames.
For commuting Toffolis P and Q, find an exact affine relation P XOR Q
in coordinates invariant under the propagated target transvection.
No new measurements or approximation changes are introduced.
"""
from pathlib import Path
import sys, re, json, hashlib, time, argparse, os
import numpy as np
B=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/baseline')
sys.path[:0]=[str(B/'round7_arithmetic'),str(B/'gate')]
os.chdir(B)
import address_inplace_physical as I
import merge_products as M
N=3133452
qs=M.split

def basis(q,full,v):
 # Extra top bit constrains ell dot v to zero. Lowest pivots prioritize
 # this invariant constraint so representable inputs cannot violate it.
 base={}
 cols=[(val<<1)|((v>>i)&1) for i,val in enumerate(q)]+[full<<1]
 for i,value in enumerate(cols):
  mask=1<<i
  while value:
   pivot=(value & -value).bit_length()-1
   if pivot not in base:base[pivot]=(value,mask);break
   a,b=base[pivot];value^=a;mask^=b
 return base

def solve(base,value):
 value<<=1;mask=0
 while value:
  pivot=(value & -value).bit_length()-1
  if pivot not in base:return None
  a,b=base[pivot];value^=a;mask^=b
 return mask

def parity(q,mask,full):
 v=full if mask>>len(q)&1 else 0
 mask&=(1<<len(q))-1
 while mask:
  k=(mask&-mask).bit_length()-1;mask&=mask-1;v^=q[k]
 return v

def candidates(lines):
 parsed=[M.split(l) for l in lines];n=1+max(q for op,ws in parsed for q in ws)
 xs=np.unique(np.r_[np.arange(1,1025),np.array([max(1,min(N,(1<<k)+d)) for k in range(1,22) for d in range(-8,9)]),np.random.default_rng(923904).integers(1,N+1,3072)]).astype(np.uint32)
 full=(1<<len(xs))-1;q=I.initial(lines,xs);stack=[];states={};depth=0
 for i,l in enumerate(lines):
  if parsed[i][0]=='CCX' and ' if ' not in l:states[i]=q[:]
  I.small_step(q,l,full,stack)
 assert not stack
 cache={};found=[];pairs=0
 for i in states:
  c,d,t=parsed[i][1];A=1<<c;D=1<<d;v=1<<t
  product=states[i][c]&states[i][d]
  for j in range(i+1,min(i+3000,len(lines))):
   op,ws=parsed[j]
   if op in ('PUSH_CONDITION','POP_CONDITION'):break
   if op=='CCX':
    if ' if ' in lines[j]:break
    a,b,u=ws
    if v&((1<<a)|(1<<b)):break
    # The first product is invariant throughout this permitted commutation.
    other=states[j][a]&states[j][b];delta=product^other
    key=(j,v)
    if key not in cache:cache[key]=basis(states[j],full,v)
    ell=solve(cache[key],delta);pairs+=1
    if ell is not None:
     assert (ell&v).bit_count()%2==0
     repl=M.linear_transvection(v,ell,n)+M.product_fanout(a,b,v^(1<<u),n)
     saving=2-sum(x.startswith('CCX ') for x in repl)
     if saving>0:
      found.append(dict(first=i,second=j,first_controls=[c,d],second_controls=[a,b],v=v,ell=ell,new=repl,saving=saving,old=[lines[i],lines[j]],sample_size=len(xs)))
    if (A|D)>>u&1:break
   elif op=='CX':
    a,u=ws
    if v>>a&1:v^=1<<u
    if A>>u&1:A^=1<<a
    if D>>u&1:D^=1<<a
   elif op=='X':
    u=ws[0]
    if A>>u&1:A^=1<<n
    if D>>u&1:D^=1<<n
   elif op=='SWAP':
    a,u=ws
    if ((v>>a)^(v>>u))&1:v^=(1<<a)|(1<<u)
    if ((A>>a)^(A>>u))&1:A^=(1<<a)|(1<<u)
    if ((D>>a)^(D>>u))&1:D^=(1<<a)|(1<<u)
   elif op in ('R','HMR'):
    if (v|A|D)>>ws[0]&1:break
   elif op in ('Z','CZ','CCZ','Z_POW'):
    if any(v>>q&1 for q in ws):break
   elif op in ('BIT_INVERT','BIT_STORE0','BIT_STORE1','INFO_TAG'):pass
   else:break
 print('CANDIDATES',len(found),'PAIRS',pairs,'BASES',len(cache),flush=True)
 return found

def certify(lines,found):
 n=1+max(I.B.qs('\n'.join(lines)));xs=np.arange(1,N+1,dtype=np.uint32);full=(1<<N)-1;q=I.initial(lines,xs);stack=[]
 byfirst={};bysecond={}
 for k,r in enumerate(found):byfirst.setdefault(r['first'],[]).append(k);bysecond.setdefault(r['second'],[]).append(k)
 products={};accepted=[]
 for i,l in enumerate(lines):
  for k in byfirst.get(i,[]):
   a,b=found[k]['first_controls'];products[k]=q[a]&q[b]
  for k in bysecond.get(i,[]):
   r=found[k];a,b=r['second_controls'];value=products.pop(k)^(q[a]&q[b])
   predicted=parity(q,r['ell'],full)
   if value==predicted:accepted.append(dict(r,full_domain=N,identity_sha256=hashlib.sha256(value.to_bytes((N+7)//8,'little')).hexdigest()))
  I.small_step(q,l,full,stack)
 assert not stack
 # Nonoverlapping replacements make each original-frame proof composable.
 accepted.sort(key=lambda r:(r['second']-r['first'])/r['saving'])
 selected=[]
 for r in accepted:
  if all(r['second']<s['first'] or s['second']<r['first'] for s in selected):selected.append(r)
 out=lines[:]
 for r in sorted(selected,key=lambda r:r['first'],reverse=True):
  i,j=r['first'],r['second'];out=out[:i]+out[i+1:j]+r['new']+out[j+1:]
 print('CERTIFIED',len(accepted),'SELECTED',len(selected),'SAVING',sum(r['saving'] for r in selected),flush=True)
 return out,selected

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('--passes',type=int,default=3);a=p.parse_args();a.input=a.input.resolve();a.output=a.output.resolve()
 lines=a.input.read_text().splitlines();old=lines[:];reports=[]
 for it in range(a.passes):
  c=candidates(lines)
  if not c:break
  lines,proof=certify(lines,c);reports.append(proof)
  if not proof:break
 text='\n'.join(lines)+'\n';a.output.with_suffix('.kmx').write_text(text)
 circuit=I.km.Circuit(text);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb');s=circuit.operation_statistics()
 rec=dict(passes=reports,original_source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),Q=circuit.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),phase_changes=False,measurement_changes=False)
 a.output.with_suffix('.proof.json').write_text(json.dumps(rec,indent=2))
 print('RESULT', {k:v for k,v in rec.items() if k!='passes'},flush=True)
