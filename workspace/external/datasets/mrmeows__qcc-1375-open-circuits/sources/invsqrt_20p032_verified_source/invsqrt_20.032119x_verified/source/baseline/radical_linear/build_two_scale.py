#!/usr/bin/env python3
"""Staged coarse-center / fine-linear circuit; independent of supplied KMB.
The coarse center square uses parity additions, and the curvature lookup is
erased before the short fine multiplier. High lookup-only output bits are
phased and erased before arithmetic. The slope and original x are restored.
"""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','radical_newton','qubit']:sys.path.insert(0,str(ROOT/d))
import kickmix as km
import reference_arithmetic as A
from phase_fused import phase_fused,normalize,unnormalize
import optimize_memory as M

def build(data):
 db=data['db'];k=data['split'];f2=data['f2'];f1=data['f1'];fy=data['fy'];rows=data['rows'];n=1<<data['address_bits'];hi=list(range(db-k,db));lo=list(range(db-k));pairs=[(i,j) for i in hi for j in hi if i<j]
 w1=max(max(r[1],r[6]) for r in rows).bit_length();w2=max(r[0] for r in rows).bit_length();S=fy-data['address_bits']-2;LB=S+2;Sf=fy-data['address_bits']-k-1;bias=1<<(Sf-1)
 low=[];high=[]
 for K2,K1,K0,qmin,qmax,rmin,rmax,cmin,cmax in rows:
  base=(K0-bias)%(1<<S)
  while base-max(qmax,cmax)<0:base+=1<<S
  assert base-min(qmin-bias,cmin)<(1<<LB),(base,qmin,qmax,cmin,cmax,LB)
  low.append(base);high.append((K0-bias-base)>>S)
 wh=max(high).bit_length();b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x');flags=normalize(b,x);R=b.alloc_qubits(w1);L=b.alloc_qubits(LB);H=b.alloc_qubits(wh);addr=km.array(list(x[db:21])+[x[21]])
 primary=[low[a]|(rows[a][1]<<LB)|(high[a]<<(LB+w1)) for a in range(2*n)];tablec=[r[0] for r in rows]
 target=km.array(list(L)+list(R)+list(H));b.init_lookup(table=primary,address=addr,target=target)
 phase_fused(b,H,flags,S-fy-10)
 b.del_lookup(table=high,address=addr,target=H);b.free(H)
 C=b.alloc_qubits(w2);b.init_lookup(table=tablec,address=addr,target=C)
 def addrow(control,coeff,target,shift,inverse):
  if shift>=len(coeff):return
  if shift>=0:off=coeff[shift:];t=target;cin=coeff[shift-1] if shift>=1 else None
  else:off=coeff;t=target[-shift:];cin=None
  b.cx(control,t);A.gadd(b,off,t,cin,sub=inverse);b.cx(control,t)
 def coarse_y(inverse):
  steps=[('linear',i,None) for i in reversed(hi)]+[('square',i,j) for i,j in pairs]
  if inverse:steps.reverse()
  for kind,i,j in steps:
   if kind=='linear':addrow(x[i],R,L,f1+22-i-fy,inverse)
   else:
    b.cx(x[i],x[j]);addrow(x[j],C,L,f2+43-i-j-fy,inverse);b.cx(x[i],x[j])
 def slope(inverse):
  seq=hi[::-1]
  if inverse:seq=seq[::-1]
  for i in seq:addrow(x[i],C,R,f2+21-i-f1,inverse)
 coarse_y(False);slope(False)
 b.del_lookup(table=tablec,address=addr,target=C);b.free(C)
 carry=b.alloc_qubits(1)[0];b.cx(L[Sf-1],carry);b.x(L[Sf-1]);fine=km.array(list(L[:Sf])+[carry])
 def fine_rows(inverse):
  seq=lo[::-1]
  if inverse:seq=seq[::-1]
  for i in seq:addrow(x[i],R,fine,f1+22-i-fy,inverse)
 fine_rows(False)
 A.gadd(b,[carry],L[Sf:])
 phase_fused(b,L,flags,-fy-10)
 A.gadd(b,[carry],L[Sf:],sub=True)
 fine_rows(True);b.x(L[Sf-1]);b.cx(L[Sf-1],carry);b.free(carry)
 C=b.alloc_qubits(w2);b.init_lookup(table=tablec,address=addr,target=C)
 slope(True);coarse_y(True)
 b.del_lookup(table=tablec,address=addr,target=C);b.free(C)
 b.del_lookup(table=[v&((1<<(LB+w1))-1) for v in primary],address=addr,target=km.array(list(L)+list(R)));b.free(L);b.free(R)
 unnormalize(b,x,flags);c=b.finish_circuit();text,Q=M.recolor(str(c).splitlines());c=km.Circuit('\n'.join(text)+'\n')
 return c,dict(w1=w1,w2=w2,LB=LB,S=S,wh=wh,fine_width=Sf+1,primary_entries=len(primary),curvature_distinct=len(set(tablec)),Q=Q,staticToff=c.operation_statistics().num_toffoli_like,model_worst_ratio=data['worst_ratio'])

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('tables');ap.add_argument('output');a=ap.parse_args();d=json.loads(Path(a.tables).read_text());c,meta=build(d);p=Path(a.output);c.to_file(p,format='kmb');p.with_suffix('.kmx').write_text(str(c));p.with_suffix('.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
