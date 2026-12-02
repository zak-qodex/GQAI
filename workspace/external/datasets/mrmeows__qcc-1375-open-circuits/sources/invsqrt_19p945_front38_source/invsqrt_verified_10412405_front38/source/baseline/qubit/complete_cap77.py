from pathlib import Path
import json,sys
import optimize_memory as O
p=Path(__file__).resolve().parents[1]
L=O.delay_constant((p/'gate'/'dirty_complement.kmx').read_text().splitlines())
selected,uncovered=O.select_stages(L,77)
L=O.rewrite_stages(L,selected)
# Replace clean-AND-controlled two-bit increments at remaining peaks by
# a dirty-ancilla 3-control X, followed by a two-control X. The dirty wire
# is restored exactly; the replaced HMR and its feedforward cancel as a unit.
count=O.live_count(L);changes=[];i=0;out=[]
while i<len(L):
 if i+5<len(L) and L[i].startswith('R q') and L[i+1].startswith('CCX ') and L[i+2].startswith('CCX '):
  d=O.qs(L[i])[0];a,b,d2=O.qs(L[i+1]);d3,t,u=O.qs(L[i+2])
  if d==d2==d3 and L[i+3]==f'CX q{d} q{t}' and L[i+4].startswith(f'HMR q{d} ') and L[i+5].startswith(f'CZ q{a} q{b} if b') and max(count[i:i+6])>77:
   dirty=next(q for q in range(22) if q not in [a,b,d,t,u])
   out.extend([f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CCX q{a} q{b} q{t}'])
   changes.append(dict(line=i,a=a,b=b,t=t,u=u,dirty=dirty));i+=6;continue
 out.append(L[i]);i+=1
out,Q=O.recolor(out)
name=p/'qubit'/'cap77_complete.kmx';name.write_text('\n'.join(out)+'\n')
report=dict(Q=Q,majority_rewrites=len(selected),tail_rewrites=len(changes),extra_toffolis=len(selected)+3*len(changes),tails=changes)
name.with_suffix('.json').write_text(json.dumps(report,indent=2));print(report)
import kickmix as km
c=km.Circuit.from_file(name);c.to_file(str(name.with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics().num_toffoli_like)
