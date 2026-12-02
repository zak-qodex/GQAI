#!/usr/bin/env python3
"""Build a wider-table, purely linear inverse-square-root circuit.
The independent table is built by linear_model.py. Normalization, Gidney
addition, and mirrored shift helpers are attributed to Sumit Chongder's
Apache-2.0 reference (reference_arithmetic.py). The new approximation is a
single unscaled 1024-line table, with sqrt(2) scaling moved into rotations.
"""
from pathlib import Path
from fractions import Fraction
import sys,json,math,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'official/kickmix'))
import kickmix as km
import reference_arithmetic as A

def build(data,split=None):
 db=data['db'];fy=data['result_precision'];f1=data['slope_precision'];rows=data['rows'];w1=max(r[0] for r in rows).bit_length()
 # One overlapping carry bit separates a small arithmetic word from the high constant.
 S=fy-data['address_bits']-1;LB=S+1;lt=[];ht=[]
 for K1,K0,qmin,qmax in rows:
  z=K0%(1<<S)
  while z-qmax<0:z+=1<<S
  if z-qmin>=(1<<LB):LB=S+2
  lt.append(z);ht.append((K0-z)>>S)
 wh=max(ht).bit_length();b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x');flags=b.alloc_qubits(5);R=b.alloc_qubits(w1);L=b.alloc_qubits(LB);H=b.alloc_qubits(wh)
 target=km.array(list(L)+list(R)+list(H));addr=x[db:21]
 table=[lt[a]|(rows[a][0]<<LB)|(ht[a]<<(LB+w1)) for a in range(1<<data['address_bits'])]
 A.normalize(b,x,flags)
 b.init_lookup(table=table,address=addr,target=target)
 def yrows(inverse):
  seq=list(reversed(range(db)))
  if inverse:seq.reverse()
  for i in seq:
   sh=f1+22-i-fy
   if sh>=0:off=R[sh:];t=L;cin=R[sh-1] if sh>=1 else None
   else:off=R;t=L[-sh:];cin=None
   b.cx(x[i],t);A.gadd(b,off,t,cin,sub=inverse);b.cx(x[i],t)
 yrows(False)
 A.gadd(b,L[S:LB],H)
 ext=b.alloc_qubits(10);Y=km.array(list(L[:S])+list(H)+list(ext))
 A.shift_stages(b,flags,Y,S+wh,False)
 # Exact real-valued phase scale (rounded once to the backend's 127-bit angle).
 # sqrt(2) written with 80 decimal digits avoids float-64 cancellation in long shifts.
 import decimal
 with decimal.localcontext() as ctx:
  ctx.prec=85;r=Fraction(str(decimal.Decimal(2).sqrt()/2));tot=Fraction(0)
 for j,q in enumerate(Y):
  a=Fraction(2)**(j-fy-9);delta=a*(1-r)/2
  b.z_pow(q,a*r+delta);b.cx(flags[0],q);b.z_pow(q,-delta);b.cx(flags[0],q);tot+=delta
 b.z_pow(flags[0],tot)
 A.shift_stages(b,flags,Y,S+wh,True);b.free(ext)
 A.gadd(b,L[S:LB],H,sub=True);yrows(True)
 b.del_lookup(table=table,address=addr,target=target);b.free(target)
 A.unnormalize(b,x,flags);b.free(flags)
 return b.finish_circuit(),dict(w1=w1,LB=LB,S=S,wh=wh,fine_phase_count=2*len(Y)+1)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('tables');ap.add_argument('output');a=ap.parse_args();data=json.loads(Path(a.tables).read_text());c,meta=build(data);p=Path(a.output);c.to_file(p,format='kmb');p.with_suffix('.kmx').write_text(str(c));meta.update(Q=c.num_qubits,staticToff=c.operation_statistics().num_toffoli_like,model_worst_ratio=data['worst_ratio']);p.with_suffix('.json').write_text(json.dumps(meta,indent=2));print(meta)
