import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','phase','radical_phase']:sys.path.insert(0,str(ROOT/d))
import rotation_calibration as R
import address_probe as A
import kickmix as km
D=np.load(ROOT/'phase/phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs']
source=ROOT/'radical_norm/structural68_stream_exact.kmx';lines,rots=R.parse_kmx(source.read_text())
oldlines,oldrots=R.parse_kmx((ROOT/'baseline.kmx').read_text());oldfree=[i for i,r in enumerate(oldrots) if r['counted']];free=[i for i,r in enumerate(rots) if r['counted']]
assert [oldrots[i]['t'] for i in oldfree]==[rots[i]['t'] for i in free]
start=15995;states=A.states_at(lines,start);feature=A.unpack(states[56]);B=np.c_[B0[:,oldfree],feature]
theta=np.array([R.theta_units(rots[i]['t'])[0] for i in free]+[0],dtype=np.int64)
order=np.argsort(np.abs(theta[:-1]));reports=[]
# Any one small-angle deletion; selected pairs after those.
choices=[[int(j)] for j in order[:7]]+[[int(order[0]),int(order[j])] for j in range(1,5)]+[[int(j) for j in order[:3]]]
for dropped in choices:
 keep=[i for i in range(45) if i not in dropped];shift=-(B[:,dropped].astype(np.int64)@theta[dropped]);bound=max([2**39]+[4*abs(int(theta[j])) for j in dropped])
 print('FIT',dropped,'angles',[float(rots[free[j]]['t']) for j in dropped],flush=True)
 dd,m=R.fit(err,tol,B,keep,shift,bound_units=bound,start=4096,add=500,verbose=False)
 d=np.zeros(45,dtype=np.int64);d[keep]=dd;d[dropped]=-theta[dropped]
 margin,iw=R.exact_margin(err,tol,B,d);nf=len(keep)
 estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+nf*(.56*math.log2(nf*2**64/(math.pi*margin))+5.3))/4)
 report=dict(q=56,checkpoint=start,dropped=dropped,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());reports.append(report)
 print({k:v for k,v in report.items() if k!='deltas'},flush=True)
 key='_'.join(map(str,dropped));p=ROOT/f'round3_phase/feature56_drop_{key}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 if estimate<120219.23090505149:
  out=list(lines)
  for j,(ix,r) in enumerate(zip(free,[rots[ix] for ix in free])):
   if j in dropped:out[r['line']]=''
   else:out[r['line']]=f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(d[j]),1<<63))}"
  out.insert(start,f'Z_POW q56 {R.exponent_text(Fraction(int(d[-1]),1<<63))}')
  text='\n'.join(l for l in out if l)+'\n';p.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(p.with_suffix('.kmb'),format='kmb')
(ROOT/'round3_phase/feature56_delete_summary.json').write_text(json.dumps(reports,indent=2))
