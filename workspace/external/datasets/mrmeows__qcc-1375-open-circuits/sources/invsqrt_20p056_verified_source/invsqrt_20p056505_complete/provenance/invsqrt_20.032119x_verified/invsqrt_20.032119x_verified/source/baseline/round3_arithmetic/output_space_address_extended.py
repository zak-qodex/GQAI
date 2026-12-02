#!/usr/bin/env python3
"""Concrete reversible addressing component for uniform inverse-root outputs.
Two-bit normalize to M in[1,4), then j=floor(128/sqrt(M)). A coarse eight-bit
lookup gives jseed and a14-bit crossing threshold; one comparator corrects j.
This is a component resource/domain proof, not a benchmark submission.
"""
from pathlib import Path
import sys,math,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_linear','radical_phase','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import kickmix as km
import reference_arithmetic as A
from address_probe import states_at,unpack,N

def carry_compare(b,a,t,flag):
 n=len(a);c=b.alloc_qubits(n-1);cc=list(c)+[flag]
 b.init_and(a[0],t[0],cc[0])
 for i in range(1,n):
  b.cx(cc[i-1],a[i]);b.cx(cc[i-1],t[i]);b.ccx(a[i],t[i],cc[i]);b.cx(cc[i-1],cc[i])
 b.cx(cc[-2],a[-1]);b.cx(cc[-2],t[-1])
 for i in range(n-2,0,-1):
  b.cx(cc[i-1],cc[i]);b.del_and(a[i],t[i],cc[i]);b.cx(cc[i-1],a[i]);b.cx(cc[i-1],t[i])
 b.del_and(a[0],t[0],cc[0]);b.free(c)

def build():
 b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x');f=b.alloc_qubits(4)
 for ix,d in enumerate([16,8,4,2]):
  top=x[22-d:];b.x(top);A.and_all_into(b,list(top),f[ix]);b.x(top)
  for i in reversed(range(22-d)):b.cswap(f[ix],x[i],x[i+d])
 atnorm=len(str(b.copy().finish_circuit()).splitlines()) if hasattr(b,'copy') else 0
 idx=b.create_quantum_register(7,name='index');thr=b.alloc_qubits(14);flag=b.create_quantum_register(1,name='cross')
 table=[];details=[]
 for a in range(256):
  if a<64:table.append(0);details.append([0,0]);continue
  j=math.isqrt((1<<34)//(a<<14));t=min((1<<14)-1,((1<<34)//(j*j))-(a<<14))
  assert 64<=j<=128 and 0<=t<1<<14
  table.append((j-64)|(t<<7));details.append([j,t])
 for a in range(64):table[a]=table[a+64]^table[a+128]^table[a+192]
 b.init_lookup(table=table,address=x[14:22],target=km.array(list(idx)+list(thr)))
 b.x(thr);carry_compare(b,x[:14],thr,flag[0]);b.x(thr)
 A.gadd(b,[flag[0]],idx,sub=True)
 c=b.finish_circuit();p=ROOT/'round3_arithmetic/output_space_address_extended.kmb';c.to_file(p,format='kmb');p.with_suffix('.kmx').write_text(str(c))
 L=str(c).splitlines();q=states_at(L,len(L));regs=c.register_data
 got=sum(unpack(q[int(str(v)[1:])]).astype(np.uint32)<<i for i,v in enumerate(regs['index']))+64
 xs=np.arange(1,N+1,dtype=np.uint32);norm=xs.copy()
 for d in [16,8,4,2]:norm=np.where(norm<(1<<(22-d)),norm<<d,norm)
 expected=np.floor(128/np.sqrt(norm.astype(float)/(1<<20))).astype(np.uint32)
 # Verify exact integer bounds, avoiding floating-point decisions at thresholds.
 exact_ok=(got.astype(np.uint64)**2*norm <=1<<34)&((got.astype(np.uint64)+1)**2*norm >1<<34)
 assert exact_ok.all(),int(np.flatnonzero(~exact_ok)[0])+1
 meta=dict(component_only=True,Q=c.num_qubits,Toffoli=c.operation_statistics().num_toffoli_like,
           legal_inputs_checked=N,index_min=int(got.min()),index_max=int(got.max()),all_exact_integer_boundaries=True,
           table_rows=256,legal_coarse_rows=192,illegal_rows_extended_to_remove_top_pair_products=True,comparator_bits=14,description='Forward two-bit normalization, seed+threshold QROM, exact crossing comparison, and controlled decrement only.')
 p.with_suffix('.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
if __name__=='__main__':build()
