import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math,itertools,re
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','phase','radical_phase']:sys.path.insert(0,str(ROOT/d))
import rotation_calibration as R
import address_probe as A
import kickmix as km
D=np.load(ROOT/'phase/phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs'];dual=np.load(ROOT/'phase/dual.npz')
source=ROOT/'radical_norm/structural68_stream_exact.kmx';lines,rots=R.parse_kmx(source.read_text())
oldlines,oldrots=R.parse_kmx((ROOT/'baseline.kmx').read_text());oldfree=[i for i,r in enumerate(oldrots) if r['counted']];free=[i for i,r in enumerate(rots) if r['counted']]
assert [oldrots[i]['t'] for i in oldfree]==[rots[i]['t'] for i in free]
cp=15989;states=A.states_at(lines,cp);assert states[63]==0
full=(1<<A.N)-1;ii=dual['xs'].astype(int)-1;ww=dual['weights'];eligible=[];seen=set()
for qs in [[56]]+[[56,q] for q in [43,57,53,23,20,51,22,52]]:
 for op in (['xor'] if len(qs)==1 else ['xor','or','and']):
  for inv in [False,True]:
   val=states[qs[0]]
   if len(qs)>1:
    other=states[qs[1]];val=val^other if op=='xor' else val|other if op=='or' else val&other
   if inv:val^=full
   if val in seen:continue
   seen.add(val);feature=A.unpack(val);sensitivity=abs(float(np.dot(feature[ii],ww)))
   eligible.append(dict(op=op,qs=qs,inv=inv,feature=feature,sensitivity=sensitivity))
eligible.sort(key=lambda c:c['sensitivity'],reverse=True);print('ranking',[{k:v for k,v in c.items()if k!='feature'}for c in eligible],flush=True)
results=[];theta=np.array([R.theta_units(rots[ix]['t'])[0] for ix in free]+[0],dtype=np.int64);dropped=15
# Fit replacements first. Additions are considered only for top rank functions.
for c in eligible:
 feature=c.pop('feature');B=np.c_[B0[:,oldfree],feature];keep=[j for j in range(45)if j!=dropped];shift=-B[:,dropped].astype(np.int64)*theta[dropped]
 print('FIT REPLACE',c,flush=True)
 dd,m=R.fit(err,tol,B,keep,shift,bound_units=2**39,start=4096,add=500,verbose=False)
 d=np.zeros(45,dtype=np.int64);d[keep]=dd;d[dropped]=-theta[dropped]
 margin,iw=R.exact_margin(err,tol,B,d);extra_t=int(c['op']!='xor');nf=len(keep)
 estimate=math.inf if margin<=0 else 68*(1448.093442401942+extra_t+(4+nf*(.56*math.log2(nf*2**64/(math.pi*margin))+5.3))/4)
 report=dict(**c,checkpoint=cp,dropped=dropped,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());results.append(report)
 print({k:v for k,v in report.items()if k!='deltas'},flush=True)
 key=c['op']+'_'+'_'.join(map(str,c['qs']))+('_inv'if c['inv']else'');p=ROOT/f'round3_phase/low_replace_{key}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 if estimate<120219.23090505149:
  out=list(lines)
  for j,ix in enumerate(free):
   r=rots[ix];out[r['line']]='' if j==dropped else f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(d[j]),1<<63))}"
  qs=c['qs'];g=[]
  if c['op']=='xor':
   target=qs[0]
   if len(qs)>1:g += [f'CX q{qs[1]} q{target}']
   if c['inv']:g += [f'X q{target}']
   g += [f'Z_POW q{target} {R.exponent_text(Fraction(int(d[-1]),1<<63))}']
   if c['inv']:g += [f'X q{target}']
   if len(qs)>1:g += [f'CX q{qs[1]} q{target}']
  else:
   a,b=qs;target=63
   if c['op']=='or':g += [f'CX q{a} q63',f'CX q{b} q63']
   g += [f'CCX q{a} q{b} q63']
   if c['inv']:g += ['X q63']
   g += [f'Z_POW q63 {R.exponent_text(Fraction(int(d[-1]),1<<63))}']
   if c['inv']:g += ['X q63']
   g += ['HMR q63 b9000',f'CZ q{a} q{b} if b9000']
   if c['op']=='or':g += [f'Z q{a} if b9000',f'Z q{b} if b9000']
  out[cp:cp]=g;text='\n'.join(l for l in out if l)+'\n';p.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(p.with_suffix('.kmb'),format='kmb')
 (ROOT/'round3_phase/low_feature_summary.json').write_text(json.dumps(results,indent=2))
