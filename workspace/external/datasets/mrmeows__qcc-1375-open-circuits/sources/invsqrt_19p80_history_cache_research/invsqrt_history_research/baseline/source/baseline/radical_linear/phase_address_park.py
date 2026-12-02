#!/usr/bin/env python3
"""Park addressbit20 during the first high-word phase for one Toffoli.
The initial lookup identity is x20=1 XOR H5 XOR(H4 AND x19). H4/H5 move
through the phase barrel shifts, so the random HMR phase is repaired only
when the addressbit is reconstructed after those shifts have been undone.
One early highword HMR is commuted past a disjoint CSWAP to retain H4 until
H5 has returned. Both endpoint identities are certified over all legal x.
"""
from pathlib import Path
import argparse,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['qubit','radical_linear','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import optimize_memory as M
import parked_input_allocator as P

N=3133452

def transform(L,both=False):
 rot=next(i for i,l in enumerate(L) if l.startswith('Z_POW '))
 end1=max(i for i in range(rot) if L[i].startswith('CSWAP q41 '))
 swaps=[];j=end1
 while L[j].startswith('CSWAP q41 '):swaps.append(M.qs(L[j])[1:]);j-=1
 assert len(swaps)==7,(end1,swaps)
 word=[swaps[0][0]]+[a[1] for a in swaps[:-1]];h4,h5,h6=word[4:7]
 start=max(i for i in range(end1) if L[i].startswith('CX q41 '));copy=M.qs(L[start])[1]
 if start and L[start-1]==f'R q{copy}':start-=1
 u4=next(i for i in range(rot,len(L)) if L[i]==f'CSWAP q41 q{h4} q{h5}')
 u5=next(i for i in range(u4+1,len(L)) if L[i]==f'CSWAP q41 q{h5} q{h6}')
 erase=next(i for i in range(u4+1,u5) if L[i].startswith(f'HMR q{h4} '))
 assert not any(h4 in M.qs(l) for l in L[erase+1:u5+1])
 assert not any(20 in M.qs(l) for l in L[start:u5+1])
 erase5=None;end6=None;final_h6=None
 if both:
  erase5=next(i for i in range(u5+1,len(L)) if L[i].startswith(f'HMR q{h5} '))
  end6=next(i for i in range(erase5+1,len(L)) if L[i].split()[0]=='HMR' and L[i].split()[2]=='b7')
  final_h6=M.qs(L[end6])[0]
  assert not any(h5 in M.qs(l) for l in L[erase5+1:end6])
  assert not any(21 in M.qs(l) for l in L[start:end6])
 mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);nq=1+max(map(int,M.QRE.findall('\n'.join(L))));q=[0]*nq;stack=[]
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 for i,line in enumerate(L[:end6 if both else u5+1]):
  if i==start:
   assert q[20]==mask^q[h5]^(q[h4]&q[19]),('start',i,h4,h5)
   if both:assert q[21]==q[h6]^(q[h5]&q[20]),('e_start',i,h5,h6)
  if i==erase or i==erase5:continue
  op=line.split()[0];v=M.qs(line)
  if op=='X':q[v[0]]^=mask
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op=='CSWAP':
   c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
  elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
  elif op in ('R','HMR'):q[v[0]]=0
  elif op=='PUSH_CONDITION':stack.append(q[:])
  elif op=='POP_CONDITION':assert stack.pop()==q,i
 assert not stack
 assert q[20]==mask^q[h5]^(q[h4]&q[19]),('end',u5,h4,h5)
 if both:assert q[21]==q[final_h6]^(q[h5]&q[20]),('e_end',end6,h5,final_h6)
 m=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))));out=[]
 for i,line in enumerate(L):
  if i==start:
   out.append(f'HMR q20 b{m}')
   if both:out.append(f'HMR q21 b{m+1}')
  if both and i==end6:out += [f'CX q{final_h6} q21',f'CCX q{h5} q20 q21',f'Z q21 if b{m+1}',L[erase5]]
  if i==erase or i==erase5:continue
  out.append(line)
  if i==u5:out += ['X q20',f'CX q{h5} q20',f'CCX q{h4} q19 q20',f'Z q20 if b{m}',L[erase]]
 return out,dict(park=start,restore_after=u5,moved_highword_hmr=erase,highword=word,h4=h4,h5=h5,verified_inputs=N,extra_toffolis=1+int(both),parked_inputs=[20,21] if both else [20],e_restore_before=end6)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--both',action='store_true');a=ap.parse_args();out,meta=transform(Path(a.input).read_text().splitlines(),a.both);p=Path(a.output);p.write_text('\n'.join(out)+'\n');p.with_suffix('.phasepark.json').write_text(json.dumps(meta,indent=2));colored,allocation=P.recolor(out);p.with_name(p.stem+'_allocated.kmx').write_text('\n'.join(colored)+'\n');import kickmix as km;c=km.Circuit('\n'.join(colored));c.to_file(p.with_suffix('.kmb'),format='kmb');print(meta,'Q',allocation['Q'],'livepeak',allocation['peak_live'],'staticT',c.operation_statistics().num_toffoli_like)
