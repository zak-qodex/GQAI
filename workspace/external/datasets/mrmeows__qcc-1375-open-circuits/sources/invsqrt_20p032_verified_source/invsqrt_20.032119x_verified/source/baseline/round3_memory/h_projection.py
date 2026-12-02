from pathlib import Path
import sys,json,numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'radical_phase'))
from address_probe import states_at,unpack,N
L=(ROOT/'radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines();q=states_at(L,15938);h=states_at(L,7981)
RW=[53,29,30,31,59,32,33,34,35,36,39,72,67,40,45,70,77,71];HW=[54,55,37,64,38,56,60]
r=sum(unpack(q[b]).astype(np.uint32)<<i for i,b in enumerate(RW));hv=sum(unpack(h[b]).astype(np.uint16)<<i for i,b in enumerate(HW));delta=sum(unpack(q[i]).astype(np.uint16)<<i for i in range(14))
report=[]
for extra in [0,1,2]:
 for keep in range(6,len(RW)+1):
  code=r>>(len(RW)-keep)
  if extra:code=code|((delta>>(14-extra)).astype(np.uint32)<<keep)
  n=keep+extra;low=np.full(1<<n,65535,dtype=np.uint16);hi=np.zeros(1<<n,dtype=np.uint16)
  np.minimum.at(low,code,hv);np.maximum.at(hi,code,hv);bad=(low!=65535)&(low!=hi)
  row=dict(Rtop=keep,delta_top=extra,active=int(np.sum(low!=65535)),ambiguous=int(bad.sum()));report.append(row);print(row,flush=True)
  if not bad.any():
   np.savez_compressed(ROOT/f'round3_memory/h_projection_{keep}_{extra}.npz',low=low,high=hi,RW=RW,HW=HW);break
(ROOT/'round3_memory/h_projection.json').write_text(json.dumps(report,indent=2))
