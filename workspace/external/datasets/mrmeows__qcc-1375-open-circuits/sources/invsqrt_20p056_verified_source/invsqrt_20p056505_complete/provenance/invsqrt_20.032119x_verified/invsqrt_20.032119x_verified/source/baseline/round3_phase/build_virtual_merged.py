from pathlib import Path
import sys,re,json
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','round3_phase','radical_norm','radical_phase','radical_linear']:
 sys.path.insert(0,str(ROOT/d))
import kickmix as km
import merge_build as M
import reference_arithmetic as Ar
import virtual_phase as V
from address_park import outer_runs
import address_probe as A
import borrow_allocator as B

def adder(H,c,base,bit,sub):
 b=km.CircuitBuilder();b.create_quantum_register(base,name='external')
 Ar.gadd(b,km.array([km.q(c)]),km.array([km.q(q) for q in H]),sub=sub)
 raw=[l for l in str(b.finish_circuit()).splitlines() if not l.startswith(('REGISTER','APPEND_TO_REGISTER','INFO_TAG'))]
 return [re.sub(r'\bb(\d+)\b',lambda m:'b'+str(bit+int(m[1])),l) for l in raw]

source=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'round3_phase/no_lword_delay.logical.kmx'
p=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'round3_phase/merged_virtual'
lines,meta=M.start_transform(source.read_text().splitlines());H=meta['high'];L=outer_runs(lines)[0][2]
start=lines.index('CCX q64 q58 q69',meta['new_end']);stop=lines.index('CZ q64 q58 if b0',start)+1
q=1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))))
bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
Ht=H+[q];ds=json.loads((ROOT/'round3_phase/merged_fit_33.json').read_text())['deltas']
body=[f'X q{q}']+adder(Ht,L[19],q+1,bit,False)+V.build(L[1:19]+Ht,[41,64,60,65],q+1,bit,ds)+adder(Ht,L[19],q+1,bit,True)+[f'X q{q}']
body += [f'HMR q{q} b{i+1}' for i,q in enumerate(H)]
out=lines[:start]+body+lines[stop:]
want=A.states_at(lines,stop);got=A.states_at(out,start+len(body));assert all(got[q]==v for q,v in enumerate(want) if q not in H)
assert all(got[q]==0 for q in H) and all(v==0 for v in got[len(want):])
p.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n');colored,allocation=B.recolor(out)
c=km.Circuit('\n'.join(colored)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');p.with_suffix('.kmx').write_text(str(c))
report=dict(source=str(source),Q=c.num_qubits,staticT=c.operation_statistics().num_toffoli_like,rot=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),phase_endpoint_inputs=A.N,first=meta,phase=[start,stop],allocation=allocation)
p.with_suffix('.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k not in ['allocation','first']},flush=True)
