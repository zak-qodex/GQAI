from pathlib import Path
import sys,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_norm','radical_newton','radical_phase','radical_linear','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import build_helper as B,highword_parity_products as H,phase_lword_delay as D,kickmix as km
real_search=H.search
H.search=lambda targets,omit=(),products=5,tries=1000,seed=7251:real_search(targets,omit,products,min(tries,300),seed)
real_fit=D.fit
D.fit=lambda lines,early,indices=None,exclude=(),sequential=False:real_fit(lines,early,indices,exclude,True)
read=lambda n:json.loads((ROOT/n).read_text())
lines,logical,report,late=B.build(str(km.Circuit.from_file(ROOT/'radical_norm/both_reflect76.kmx')),read('radical_newton/address_helper_scratch.json'),read('round3_memory/l4_extra.json'),read('round3_memory/l4_early.phase_lword.json'),None,read('round3_memory/l4_direct.json'),ROOT/'round3_memory/l4.before_late.kmx')
p=ROOT/'round3_memory/l4'
p.with_suffix('.logical.kmx').write_text('\n'.join(logical)+'\n');p.with_suffix('.kmx').write_text('\n'.join(lines)+'\n')
p.with_suffix('.build.json').write_text(json.dumps(report,indent=2));p.with_suffix('.late.json').write_text(json.dumps(late,indent=2))
c=km.Circuit('\n'.join(lines)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');print('DONE',c.num_qubits,c.operation_statistics(),flush=True)
