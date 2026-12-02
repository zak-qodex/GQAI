import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math,re
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[1]
for dd in ['official/kickmix','phase','radical_phase']:sys.path.insert(0,str(ROOT/dd))
import rotation_calibration as R
import address_probe as A
import kickmix as km
D=np.load(ROOT/'phase/phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs']
source=ROOT/'radical_norm/structural68_stream_exact.kmx';lines,rots=R.parse_kmx(source.read_text())
oldlines,oldrots=R.parse_kmx((ROOT/'baseline.kmx').read_text());oldfree=[i for i,r in enumerate(oldrots) if r['counted']];free=[i for i,r in enumerate(rots) if r['counted']]
assert [oldrots[i]['t'] for i in oldfree]==[rots[i]['t'] for i in free]
guard=A.unpack(A.states_at(lines,15883)[56]);BG=np.c_[B0[:,oldfree],guard]
d=np.array(json.loads((ROOT/'round3_phase/feature_56.json').read_text())['deltas'],dtype=np.int64)
shift=BG.astype(np.int64)@d;slack=tol.astype(np.int64)-abs(err+shift);ii=np.argpartition(slack,4096)[:4096];scale=2.**28
bb=BG[ii].astype(float);ee=err[ii].astype(float)/scale;tt=tol[ii].astype(float)/scale
res=linprog(np.r_[np.zeros(45),-1.],A_ub=np.vstack([np.c_[bb,np.ones(len(ii))],np.c_[-bb,np.ones(len(ii))]]),b_ub=np.r_[tt-ee,tt+ee],bounds=[(-2.**39/scale,2.**39/scale)]*45+[(None,None)],method='highs')
assert res.success,res.message
weights=res.ineqlin.marginals[:len(ii)]-res.ineqlin.marginals[len(ii):];active=np.flatnonzero(abs(weights)>1e-9);ss=xs[ii[active]].astype(np.uint32);weights=weights[active]
print('dual',len(ss),'margin',res.x[-1]*scale,flush=True);np.savez(ROOT/'round3_phase/guard_dual.npz',xs=ss,weights=weights)
ns=len(ss);mask=(1<<ns)-1;qr=re.compile(r'\bq(\d+)\b');Nq=68;q=[0]*Nq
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
  if sensitivity>0.15:eligible.append(dict(sensitivity=sensitivity,q=target,checkpoint=ix+1,samplebits=bits,preceding=line))
eligible.sort(key=lambda t:t['sensitivity'],reverse=True);print('ranking',eligible[:24],flush=True)
(ROOT/'round3_phase/joint_feature_ranking.json').write_text(json.dumps(eligible,indent=2))
candidates=eligible[:14]
for lo,hi in [(8000,12000),(12000,13934),(13934,15000),(15000,15970)]:
 for c in [c for c in eligible if lo<=c['checkpoint']<hi][:2]:
  if c not in candidates:candidates.append(c)
checkpoints={c['checkpoint']:[] for c in candidates}
for c in candidates:checkpoints[c['checkpoint']].append(c)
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
results=[];theta=np.array([R.theta_units(rots[ix]['t'])[0] for ix in free]+[0,0],dtype=np.int64)
for c in candidates:
 feature=c.pop('feature');B=np.c_[BG,feature]
 for dropped in [[],[15]]:
  keep=[j for j in range(46)if j not in dropped];ss=-(B[:,dropped].astype(np.int64)@theta[dropped]) if dropped else np.zeros(len(err))
  print('FIT',c,'drop',dropped,flush=True)
  dd,m=R.fit(err,tol,B,keep,ss,bound_units=2**39,start=4096,add=500,verbose=False)
  d=np.zeros(46,dtype=np.int64);d[keep]=dd;d[dropped]=-theta[dropped]
  margin,iw=R.exact_margin(err,tol,B,d);nf=len(keep)
  estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+nf*(.56*math.log2(nf*2**64/(math.pi*margin))+5.3))/4)
  report=dict(**c,dropped=dropped,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());results.append(report)
  print({k:v for k,v in report.items()if k!='deltas'},flush=True)
  key=f"{c['checkpoint']}_{c['q']}"+('_drop15'if dropped else'');p=ROOT/f'round3_phase/joint_{key}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
  if estimate<120219.23090505149:
   out=list(lines)
   for j,ix in enumerate(free):
    r=rots[ix];out[r['line']]=''if j in dropped else f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(d[j]),1<<63))}"
   insert={15883:[f'Z_POW q56 {R.exponent_text(Fraction(int(d[-2]),1<<63))}']}
   insert.setdefault(c['checkpoint'],[]).append(f"Z_POW q{c['q']} {R.exponent_text(Fraction(int(d[-1]),1<<63))}")
   text='\n'.join(l for ix,line in enumerate(out)for l in insert.get(ix,[])+[line]if l)+'\n';p.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(p.with_suffix('.kmb'),format='kmb')
  (ROOT/'round3_phase/joint_feature_summary.json').write_text(json.dumps(results,indent=2))
