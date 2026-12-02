from pathlib import Path
import sys,json,re,numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['round3_arithmetic','radical_phase','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import anf_qrom as A,kickmix as km
from address_probe import states_at,unpack,N
p=ROOT/'round3_arithmetic/output_space_address_extended.kmb';c=km.Circuit.from_file(p);L=str(c).splitlines()
s=next(i for i,l in enumerate(L) if '@enter:lookup' in l);e=max(i for i,l in enumerate(L) if '@exit:lookup' in l)+1
body=[l for l in L[s:e] if not l.startswith('INFO_TAG ')]
tables=A.truth(body,0,len(body));new,meta=A.compile_anf(tables,48,1,list(range(8)))
assert A.truth(new,0,len(new))==tables
out=L[:s]+new+L[e:];c=km.Circuit('\n'.join(out)+'\n');o=p.with_name('output_space_anf.kmb');c.to_file(o,format='kmb');o.with_suffix('.kmx').write_text(str(c))
q=states_at(out,len(out));ids=[int(str(v)[1:]) for v in c.register_data['index']]
got=sum(unpack(q[v]).astype(np.uint32)<<i for i,v in enumerate(ids))+64
xs=np.arange(1,N+1,dtype=np.uint32);norm=xs.copy()
for d in [16,8,4,2]:norm=np.where(norm<(1<<(22-d)),norm<<d,norm)
okay=(got.astype(np.uint64)**2*norm <=1<<34)&((got.astype(np.uint64)+1)**2*norm >1<<34)
assert okay.all()
meta.update(component_only=True,Q=c.num_qubits,Toffoli=c.operation_statistics().num_toffoli_like,lookup_toffolis=sum(l.startswith('CCX ') for l in new),normalization_toffolis=84,comparison_and_index_update_toffolis=20,legal_inputs_checked=N,index_min=int(got.min()),index_max=int(got.max()),all_exact_integer_boundaries=True)
o.with_suffix('.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
