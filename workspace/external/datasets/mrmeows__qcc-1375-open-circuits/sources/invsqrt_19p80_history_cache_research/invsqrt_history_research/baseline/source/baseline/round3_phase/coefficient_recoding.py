"""Perturb the outer seed by a reversible low-bit affine recoding.
The inverse recoding is after inverse outer arithmetic, before all decoders.
All inserted gates are Clifford; the original QROM/curvature paths are retained.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math,itertools
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for dd in ['official/kickmix','phase','radical_phase']:sys.path.insert(0,str(ROOT/dd))
import rotation_calibration as R
import address_probe as A
import address_park as P
import kickmix as km
D=np.load(ROOT/'phase/phase_data.npz');B0=D['bits'];err=D['err'];tol=D['tol'];xs=D['xs']
source=ROOT/'radical_norm/structural68_stream_exact.kmx';lines,rots=R.parse_kmx(source.read_text())
oldlines,oldrots=R.parse_kmx((ROOT/'baseline.kmx').read_text());oldfree=[i for i,r in enumerate(oldrots) if r['counted']];free=[i for i,r in enumerate(rots) if r['counted']]
assert [oldrots[i]['t'] for i in oldfree]==[rots[i]['t'] for i in free]
runs=P.outer_runs(lines);entry=runs[0][0];exit=runs[-1][1];lw=runs[0][2];phase=15968
seed=A.states_at(lines,entry);end=A.states_at(lines,phase)
# Last unshifted phase-word checkpoint is before the CCX handling shift2.
print('boundaries',entry,exit,phase,'word',lw,flush=True)
u=sum(A.unpack(end[q]).astype(np.uint32)<<j for j,q in enumerate(lw))
s=sum(A.unpack(end[q]).astype(np.uint8)*w for q,w in zip([20,51,22,52],[1,2,4,8]))
oldlo=sum(B0[:,17+j].astype(np.uint32)<<j for j in range(29));pred=(u>>1)<<s
print('shift checks',int(np.count_nonzero(pred!=oldlo)),np.unique(s,return_counts=True),flush=True)
assert np.array_equal(pred,oldlo)
lo=sum(A.unpack(seed[q]).astype(np.uint32)<<j for j,q in enumerate(lw[:3]));theta=np.array([R.theta_units(oldrots[i]['t'])[0] for i in range(len(oldrots))],dtype=np.int64)
# Enumerate 2-bit affine invertible maps, described by a small reversible circuit.
seqs={tuple(range(4)):[]};todo=[tuple(range(4))]
ops=[('x',0),('x',1),('cx',0,1),('cx',1,0)]
while todo:
 truth=todo.pop(0);seq=seqs[truth]
 for op in ops:
  out=[]
  for x in truth:
   y=x^(1<<op[1]) if op[0]=='x' else x^(((x>>op[1])&1)<<op[2]);out.append(y)
  key=tuple(out)
  if key not in seqs:seqs[key]=seq+[op];todo.append(key)
assert len(seqs)==24
results=[]
for key,gates in sorted(seqs.items(),key=lambda kv:(len(kv[1]),kv[0])):
 if not gates:continue
 delta=np.array(key,dtype=np.int64)[lo&3]-(lo&3).astype(np.int64)
 newu=((u.astype(np.int64)+delta)&((1<<20)-1)).astype(np.uint32);newv=(newu>>1)<<s
 Blo=((newv[:,None]>>np.arange(29,dtype=np.uint32))&1).astype(np.uint8);Bnew=np.c_[B0[:,:17],Blo]
 de=(Blo.astype(np.int64)-B0[:,17:].astype(np.int64))@theta[17:]
 e=err+de
 print('FIT',key,gates,'changed',int(np.count_nonzero(de)),flush=True)
 dd,m=R.fit(e,tol,Bnew,oldfree,np.zeros(len(err)),bound_units=2**39,start=4096,add=500,verbose=False)
 d=np.zeros(46,dtype=np.int64);d[oldfree]=dd;margin,iw=R.exact_margin(e,tol,Bnew,d)
 estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+44*(.56*math.log2(44*2**64/(math.pi*margin))+5.3))/4)
 report=dict(map=list(key),gates=gates,entry=entry,exit=exit,phase=phase,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());results.append(report)
 print({k:v for k,v in report.items()if k!='deltas'},flush=True)
 keyname=''.join(map(str,key));p=ROOT/f'round3_phase/recode_{keyname}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 if estimate<120219.23090505149:
  out=list(lines)
  for j,ix in enumerate(free):
   r=rots[ix];out[r['line']]=f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(dd[j]),1<<63))}"
  gate_lines=[f'X q{lw[g[1]]}'if g[0]=='x'else f'CX q{lw[g[1]]} q{lw[g[2]]}'for g in gates]
  insert={entry:gate_lines,exit:list(reversed(gate_lines))};text='\n'.join(l for ix,line in enumerate(out)for l in insert.get(ix,[])+[line])+'\n'
  p.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(p.with_suffix('.kmb'),format='kmb')
 (ROOT/'round3_phase/coefficient_recoding_summary.json').write_text(json.dumps(results,indent=2))
