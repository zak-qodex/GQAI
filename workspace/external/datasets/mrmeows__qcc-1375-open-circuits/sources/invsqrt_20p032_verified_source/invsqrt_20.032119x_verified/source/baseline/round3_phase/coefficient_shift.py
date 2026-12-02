from pathlib import Path
src=Path(__file__).with_name('coefficient_recoding.py').read_text();exec(src.split('# Enumerate 2-bit')[0])
results=[]
for delta in [-2,-1,1,2]:
 newu=((u.astype(np.int64)+delta)&((1<<20)-1)).astype(np.uint32);newv=(newu>>1)<<s
 Blo=((newv[:,None]>>np.arange(29,dtype=np.uint32))&1).astype(np.uint8);Bnew=np.c_[B0[:,:17],Blo]
 de=(Blo.astype(np.int64)-B0[:,17:].astype(np.int64))@theta[17:];e=err+de
 print('FIT shift',delta,'changed',int(np.count_nonzero(de)),flush=True)
 for dropped in [[],[17]]:
  keep=[j for j in oldfree if j not in dropped];shift=-(Bnew[:,dropped].astype(np.int64)@theta[dropped])if dropped else np.zeros(len(err))
  dd,m=R.fit(e,tol,Bnew,keep,shift,bound_units=2**39,start=4096,add=500,verbose=False)
  d=np.zeros(46,dtype=np.int64);d[keep]=dd;d[dropped]=-theta[dropped];margin,iw=R.exact_margin(e,tol,Bnew,d);nf=len(keep)
  estimate=math.inf if margin<=0 else 68*(1448.093442401942+8+(4+nf*(.56*math.log2(nf*2**64/(math.pi*margin))+5.3))/4)
  report=dict(shift=delta,dropped=dropped,entry=entry,exit=exit,phase=phase,margin=margin,worst_x=int(xs[iw]),estimate=estimate,deltas=d.tolist());results.append(report)
  print({k:v for k,v in report.items()if k!='deltas'},flush=True)
  keyname=('p'if delta>0 else'm')+str(abs(delta))+('_drop17'if dropped else'');p=ROOT/f'round3_phase/shift_{keyname}';p.with_suffix('.json').write_text(json.dumps(report,indent=2))
 (ROOT/'round3_phase/coefficient_shift_summary.json').write_text(json.dumps(results,indent=2))
