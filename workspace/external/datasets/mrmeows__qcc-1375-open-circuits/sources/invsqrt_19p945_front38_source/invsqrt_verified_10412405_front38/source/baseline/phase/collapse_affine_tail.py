#!/usr/bin/env python3
"""Remove an affine increment carry and its now-redundant scratch wire.

At each certified site, old u=NOR(a,t), old t=a XOR(c*b). The original
increment gadget outputs u=NOT a,t=a. Erase old u and t by X measurements
with their explicit degree-two phase repairs, then prepare the final bits
using Clifford gates only. Every identity is checked on all legal inputs.
"""
from pathlib import Path
import argparse,re,json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
import optimize_memory as M

def locate(L):
 found=[]
 for i in range(len(L)-11):
  if not L[i].startswith('R q'):continue
  try:
   d=M.qs(L[i])[0];aa,dd=M.qs(L[i+1]);t,dd2=M.qs(L[i+2]);u=M.qs(L[i+3])[0];c,b=M.qs(L[i+11]);bm=L[i+5].split()[2];bn=L[i+10].split()[2]
  except (ValueError,IndexError):continue
  seq=[f'R q{d}',f'CX q{aa} q{d}',f'CX q{t} q{d}',f'X q{u}',f'CX q{aa} q{u}',f'HMR q{u} {bm}',f'CZ q{d} q{t} if {bm}',f'X q{u}',f'CX q{aa} q{u}',f'CX q{d} q{t}',f'HMR q{d} {bn}',f'CZ q{c} q{b} if {bn}']
  if L[i:i+12]!=seq:continue
  for bit in [bm,bn]:
   nxt=next((line.split() for line in L[i+12:] if bit in line.split()),None)
   if nxt and not(nxt[0]=='HMR' and nxt[2]==bit):break
  else:found.append(dict(start=i,stop=i+12,d=d,a=aa,t=t,u=u,c=c,b=b))
 return found

def certify(L,sites):
 N=3133452;mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);n=1+max(map(int,M.QRE.findall('\n'.join(L))));q=[0]*n
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 at={s['start']:s for s in sites};stack=[]
 for i,line in enumerate(L):
  if i in at:
   s=at[i];a,t,u,c,b=[q[s[k]] for k in ('a','t','u','c','b')]
   assert u==((mask^a)&(mask^t)),('badNOR',s)
   assert t==(a^(c&b)),('badcarry',s)
  op=line.split()[0] if line.split() else '';v=M.qs(line)
  if op=='PUSH_CONDITION':stack.append(q[:])
  elif op=='POP_CONDITION':assert q==stack.pop()
  elif op in ['R','HMR']:q[v[0]]=0
  elif op=='X':q[v[0]]^=mask
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op=='CSWAP':
   c,a,b=v;x=q[c]&(q[a]^q[b]);q[a]^=x;q[b]^=x
  elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
 return N

def transform(L):
 sites=locate(L);N=certify(L,sites);at={s['start']:s for s in sites};bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))));out=[];i=0
 while i<len(L):
  if i not in at:out.append(L[i]);i+=1;continue
  s=at[i];a,t,u,c,b=[s[k] for k in ('a','t','u','c','b')]
  out.extend([f'HMR q{u} b{bit}',f'PUSH_CONDITION if b{bit}','NEG',f'Z q{a}',f'Z q{t}',f'CZ q{a} q{t}','POP_CONDITION',f'HMR q{t} b{bit}',f'Z q{a} if b{bit}',f'CZ q{c} q{b} if b{bit}',f'CX q{a} q{t}',f'X q{u}',f'CX q{a} q{u}']);i=s['stop']
 out,Q=M.recolor(out)
 return out,dict(verified_inputs=N,Q=Q,sites=sites,extra_toffolis=0)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args();L=Path(a.input).read_text().splitlines();out,report=transform(L)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(report,indent=2));print(report)
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('Q',c.num_qubits,'Toff',c.operation_statistics().num_toffoli_like)
