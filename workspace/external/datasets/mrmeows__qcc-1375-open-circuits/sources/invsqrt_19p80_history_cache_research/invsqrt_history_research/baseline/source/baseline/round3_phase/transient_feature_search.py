"""Search phase corrections on already available transient arithmetic bits.
Every candidate inserts one unconditional Z_POW at a known program point;
no measured bit is read and the basis permutation is unchanged.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math,re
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
ss=dual['xs'].astype(np.uint32);weights=dual['weights'];ns=len(ss);mask=(1<<ns)-1;qr=re.compile(r'\bq(\d+)\b');Nq=68
q=[0]*Nq
for i in range(22):q[i]=sum(int((x>>i)&1)<<j for j,x in enumerate(ss))
seen=set([0,mask]);eligible=[];depth=0
for ix,line in enumerate(lines[:17000]):
 tok=line.split();op=tok[0];v=list(map(int,qr.findall(line)));changed=[]
 if op=='X':q[v[0]]^=mask;changed=v
 elif op=='CX':q[v[1]]^=q[v[0]];changed=[v[1]]
 elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]];changed=[v[2]]
 elif op=='CSWAP':c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z;changed=[a,b]
 elif op in ['R','HMR']:q[v[0]]=0
 elif op=='PUSH_CONDITION':depth+=1
 elif op=='POP_CONDITION':depth-=1
 if depth:continue
 for target in changed:
  bits=q[target]
  if bits in seen:continue
  seen.add(bits);feature=np.array([(bits>>j)&1 for j in range(ns)])
  sensitivity=abs(float(np.dot(feature,weights)))
  if sensitivity>0.1:eligible.append(dict(sensitivity=sensitivity,q=target,checkpoint=ix+1,samplebits=bits,preceding=line))
eligible.sort(key=lambda t:t['sensitivity'],reverse=True)
print('unique sample features',len(seen),'eligible',len(eligible),'ranking',eligible[:30],flush=True)
(ROOT/'round3_phase/transient_feature_ranking.json').write_text(json.dumps(eligible,indent=2))
# Ranking on the dual optimum, supplemented by regional diversity.
candidates=eligible[:24]
for lo,hi in [(0,8000),(8000,12000),(12000,14000),(14000,15000),(15000,15970),(15970,17000)]:
 for c in [c for c in eligible if lo<=c['checkpoint']<hi][:3]:
  if c not in candidates:candidates.append(c)
candidates.sort(key=lambda c:c['checkpoint']);checkpoints={c['checkpoint']:[] for c in candidates}
for c in candidates:checkpoints[c['checkpoint']].append(c)
# One exhaustive Boolean pass records selected feature columns.
xx=np.arange(1,A.N+1,dtype=np.uint32);mask=(1<<A.N)-1;q=[0]*Nq
for i in range(22):q[i]=int.from_bytes(np.packbits(((xx>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
for ix,line in enumerate(lines[:max(checkpoints)]):
 op=line.split()[0];v=list(map(int,qr.findall(line)))
 if op=='X':q[v[0]]^=mask
 elif op=='CX':q[v[1]]^=q[v[0]]
 elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
 elif op=='CSWAP':c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
 elif op in ['R','HMR']:q[v[0]]=0
 for c in checkpoints.get(ix+1,[]):c['feature']=A.unpack(q[c['q']])
results=[]
for c in sorted(candidates,key=lambda c:c['sensitivity'],reverse=True):
 feature=c.pop('feature');B=np.c_[B0[:,oldfree],feature];print('FIT',c,flush=True)
 d,m=R.fit(err,tol,B,list(range(45)),np.zeros(len(err)),bound_units=2**39,start=4096,add=500,verbose=False)
 margin,iw=R.exact_margin(err,tol,B,d)
 estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+45*(.56*math.log2(45*2**64/(math.pi*margin))+5.3))/4)
 report=dict(**c,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());results.append(report)
 print({k:v for k,v in report.items() if k!='deltas'},flush=True)
 key=f"{c['checkpoint']}_{c['q']}";p=ROOT/f'round3_phase/transient_{key}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 if estimate<120219.23090505149:
  out=list(lines)
  for j,ix in enumerate(free):
   r=rots[ix];out[r['line']]=f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(d[j]),1<<63))}"
  out.insert(c['checkpoint'],f"Z_POW q{c['q']} {R.exponent_text(Fraction(int(d[-1]),1<<63))}")
  text='\n'.join(out)+'\n';p.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(p.with_suffix('.kmb'),format='kmb')
 (ROOT/'round3_phase/transient_feature_summary.json').write_text(json.dumps(results,indent=2))
