"""Use certified carry-prefix streaming for the four remaining68Q peaks."""
from pathlib import Path
import json
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phase'),str(ROOT/'radical_norm'),str(ROOT/'qubit')]
import stream_carries as S
import borrow_allocator as B

L=Path('radical_newton/structural68.before_carries.kmx').read_text().splitlines()
active=set(range(22));annotated=[];resets=[]
for i,l in enumerate(L):
    v=B.qs(l)
    if l.startswith('CCX ') and v[-1] not in active:
        annotated.append(f'R q{v[-1]}');resets.append(i)
    active.update(v)
    annotated.append(l)
    if l.startswith('HMR '):active.remove(v[0])
S.M.live_count=B.live_count
groups=S.S.carry_functions(annotated,S.SM.chains(annotated,8),complements=True)
selected,blocked=S.choose(annotated,groups,68)
bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(annotated))))
out,report=S.rewrite(annotated,selected,bit)
out,alloc=B.recolor(out)
p=Path('radical_newton/structural68_stream.kmx');p.write_text('\n'.join(out)+'\n')
import kickmix as km
c=km.Circuit('\n'.join(out)+'\n');c.to_file(str(p.with_suffix('.kmb')),format='kmb')
r=dict(Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,
       carry_mean_delta=sum(x['cost'] for x in report),total_mean_delta=4+sum(x['cost'] for x in report),
       cuts=report,blocked=blocked,zero_resets_inserted=len(resets),full_domain_carry_certificate=3133452,
       allocation={k:v for k,v in alloc.items() if k!='allocations'})
p.with_suffix('.memory.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
