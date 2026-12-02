"""Exact j=floor(256*y) addressing on the existing one-bit normalized grid.
Component only: no claim that this is a complete invsqrt phase circuit.
"""
from pathlib import Path
import sys,math,json,re,numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['round3_arithmetic','radical_newton','radical_linear','radical_phase','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import kickmix as km,anf_qrom as ANF,reference_arithmetic as A,phase_fused as P
from output_space_address import carry_compare
from address_probe import states_at,unpack,N
b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x');flags=P.normalize(b,x)
idx=b.create_quantum_register(8,name='index');thr=b.alloc_qubits(14);flag=b.create_quantum_register(1,name='cross')
table=[]
for a in range(256):
 e,k=divmod(a,128);lo=(128+k)<<14;num=1<<(36+e);j=math.isqrt(num//lo);t=min((1<<14)-1,num//(j*j)-lo)
 assert 128<=j<=256 and 0<=t<1<<14
 table.append((j-128)|(t<<8))
b.init_lookup(table=table,address=x[14:22],target=km.array(list(idx)+list(thr)))
b.x(thr);carry_compare(b,x[:14],thr,flag[0]);b.x(thr);A.gadd(b,[flag[0]],idx,sub=True)
c=b.finish_circuit();L=str(c).splitlines();s=next(i for i,l in enumerate(L) if '@enter:lookup' in l);e=max(i for i,l in enumerate(L) if '@exit:lookup' in l)+1
body=[l for l in L[s:e] if not l.startswith('INFO_TAG ')];tabs=ANF.truth(body,0,len(body));new,meta=ANF.compile_anf(tabs,1000,1,list(range(8)))
reserved=set(range(26))|set(tabs)|{int(str(v)[1:]) for v in c.register_data['cross']}
free=[q for q in range(c.num_qubits) if q not in reserved]
assert len(free)>=meta['scratch']
new=[re.sub(r'\bq(\d+)\b',lambda m:'q'+str(free[int(m[1])-1000]) if int(m[1])>=1000 else m[0],l) for l in new]
assert ANF.truth(new,0,len(new))==tabs
L=L[:s]+new+L[e:];c=km.Circuit('\n'.join(L)+'\n');p=ROOT/'round3_arithmetic/output_space_address_p8.kmb';c.to_file(p,format='kmb');p.with_suffix('.kmx').write_text(str(c))
q=states_at(L,len(L));got=sum(unpack(q[int(str(v)[1:])]).astype(np.uint32)<<i for i,v in enumerate(c.register_data['index']))+128
xs=np.arange(1,N+1,dtype=np.uint32);norm=xs.copy();shift=np.zeros(N,dtype=np.uint8)
for d in [16,8,4,2,1]:
 mask=norm<(1<<(22-d));norm=np.where(mask,norm<<d,norm);shift+=(mask*d).astype(np.uint8)
num=(np.uint64(1)<<36)<<(shift.astype(np.uint64)&1)
correct=(got.astype(np.uint64)**2*norm<=num)&((got.astype(np.uint64)+1)**2*norm>num)
assert correct.all(),int(np.flatnonzero(~correct)[0])+1
meta.update(component_only=True,Q=c.num_qubits,Toffoli=c.operation_statistics().num_toffoli_like,lookup_toffolis=sum(l.startswith('CCX ') for l in new),comparison_and_index_update_toffolis=21,legal_inputs_checked=N,index_min=int(got.min()),index_max=int(got.max()),all_exact_integer_boundaries=True)
p.with_suffix('.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
