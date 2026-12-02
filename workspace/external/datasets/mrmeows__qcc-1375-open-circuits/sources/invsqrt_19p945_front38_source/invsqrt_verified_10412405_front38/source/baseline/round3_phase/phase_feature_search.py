import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','phase','radical_phase']:
 sys.path.insert(0,str(ROOT/d))
import rotation_calibration as R
import address_probe as A
import kickmix as km
D=np.load(ROOT/'phase/phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs'];dual=np.load(ROOT/'phase/dual.npz')
source=ROOT/'radical_norm/structural68_stream_exact.kmx';lines,rots=R.parse_kmx(source.read_text())
oldlines,oldrots=R.parse_kmx((ROOT/'baseline.kmx').read_text());oldfree=[i for i,r in enumerate(oldrots) if r['counted']];free=[i for i,r in enumerate(rots) if r['counted']]
assert [oldrots[i]['t'] for i in oldfree]==[rots[i]['t'] for i in free]
# State just before the second phase's first rotation-read computation.
second=next(r['line'] for r in rots if float(r['t'])<1e-9)
start=max(i for i in range(second) if lines[i].startswith('CSWAP '))+1
states=A.states_at(lines,start);ii=dual['xs'].astype(int)-1;weights=dual['weights'];eligible=[]
for q,v in enumerate(states):
 if v==0 or v==(1<<A.N)-1:continue
 bits=A.unpack(v)
 if any(np.array_equal(bits,B0[:,j]) for j in oldfree):continue
 sensitivity=abs(float(np.dot(bits[ii],weights)))
 eligible.append((sensitivity,q,bits))
eligible.sort(key=lambda t:t[0],reverse=True)
print('checkpoint',start,'ranking',[(s,q) for s,q,_ in eligible[:15]],flush=True)
results=[]
for sensitivity,q,feature in eligible[:10]:
 B=np.c_[B0[:,oldfree],feature]
 print('FIT',q,'sensitivity',sensitivity,flush=True)
 d,m=R.fit(err,tol,B,list(range(45)),np.zeros(len(err)),bound_units=2**39,start=4096,add=500,verbose=False)
 margin,iw=R.exact_margin(err,tol,B,d)
 estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+45*(.56*math.log2(45*2**64/(math.pi*margin))+5.3))/4)
 report=dict(q=q,checkpoint=start,sensitivity=sensitivity,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist())
 print({k:v for k,v in report.items() if k!='deltas'},flush=True)
 (ROOT/f'round3_phase/feature_{q}.json').write_text(json.dumps(report,indent=2));results.append(report)
 if estimate<120219.23090505149:
  deltas={i:int(v) for i,v in zip(free,d[:-1])}
  text=R.rewrite(lines,rots,deltas,[]).splitlines()
  angle=R.exponent_text(__import__('fractions').Fraction(int(d[-1]),1<<63))
  text.insert(start,f'Z_POW q{q} {angle}')
  p=ROOT/f'round3_phase/feature_{q}';p.with_suffix('.kmx').write_text('\n'.join(text)+'\n');km.Circuit('\n'.join(text)+'\n').to_file(p.with_suffix('.kmb'),format='kmb')
(ROOT/'round3_phase/feature_search_summary.json').write_text(json.dumps(results,indent=2))
