"""Coordinate descent on integer constant coefficient offsets and phase angles."""
from pathlib import Path
src=Path(__file__).with_name('coefficient_recoding.py').read_text();exec(src.split('# Enumerate 2-bit')[0])
nshift=(21-np.floor(np.log2(xs)).astype(np.uint64));addr=((((xs.astype(np.uint64)<<nshift)>>14)&127)|((nshift&1)<<7)).astype(np.int16)
# Confirm this is a seed-table address, including both normalization parities.
for j,q in enumerate(lw):
 vals=A.unpack(seed[q]);mi=np.full(256,255,dtype=np.uint8);ma=np.zeros(256,dtype=np.uint8);np.minimum.at(mi,addr,vals);np.maximum.at(ma,addr,vals)
 assert np.all(mi == ma),j
print('address certified',np.unique(addr).size,flush=True)
oldB=B0[:,17:];oldv=oldlo;ds=list(range(-4,5));results=[]
def blo_for(d):
 nu=((u.astype(np.int64)+d)&((1<<20)-1)).astype(np.uint32);nv=(nu>>1)<<s
 return ((nv[:,None]>>np.arange(29,dtype=np.uint32))&1).astype(np.uint8)
def shift_bits(Bnew,t):
 shift=np.zeros(len(err),dtype=np.int64)
 for j in range(29):shift += (Bnew[:,j].astype(np.int64)-oldB[:,j].astype(np.int64))*int(t[17+j])
 return shift
for dropped in [[17],[17,18],[]]:
 keep=[j for j in oldfree if j not in dropped];dtheta=np.zeros(46,dtype=np.int64);dtheta[dropped]=-theta[dropped];mapping=np.zeros(256,dtype=np.int64)
 for iteration in range(5):
  currenttheta=theta+dtheta;basecorr=np.zeros(len(err),dtype=np.int64)
  for j in range(46):basecorr += B0[:,j].astype(np.int64)*int(dtheta[j])
  ee=err+basecorr;minima=[]
  for delta in ds:
   BL=blo_for(delta);corrected=ee+shift_bits(BL,currenttheta);slack=tol.astype(np.int64)-abs(corrected)
   mins=np.full(256,2**62,dtype=np.int64);np.minimum.at(mins,addr,slack);minima.append(mins)
  minima=np.array(minima);best=ds[np.argmax(minima,axis=0)[0]] if False else np.array(ds)[np.argmax(minima,axis=0)]
  # Preserve earlier choice on ties to avoid gratuitous table changes.
  for a in range(256):
   if minima[ds.index(int(mapping[a])),a]==minima[:,a].max():best[a]=mapping[a]
  changes=int(np.count_nonzero(best));same=np.array_equal(mapping,best);mapping=best
  BL=blo_for(mapping[addr]);BN=np.c_[B0[:,:17],BL];ee=err+shift_bits(BL,theta)
  fixed=-(BN[:,dropped].astype(np.int64)@theta[dropped])if dropped else np.zeros(len(err))
  print('FIT segments','dropped',dropped,'iter',iteration,'changes',changes,'choices',dict(zip(*np.unique(mapping,return_counts=True))),flush=True)
  dd,m=R.fit(ee,tol,BN,keep,fixed,bound_units=2**39,start=4096,add=600,verbose=False)
  dtheta=np.zeros(46,dtype=np.int64);dtheta[keep]=dd;dtheta[dropped]=-theta[dropped]
  margin,iw=R.exact_margin(ee,tol,BN,dtheta);nf=len(keep)
  estimate=math.inf if margin<=0 else 68*(1448.093442401942+(4+nf*(.56*math.log2(nf*2**64/(math.pi*margin))+5.3))/4)
  report=dict(dropped=dropped,iteration=iteration,margin=margin,worst_x=int(xs[iw]),estimate_before_recoding=estimate,changed_segments=changes,delta_map=mapping.tolist(),deltas=dtheta.tolist());results.append(report)
  print({k:v for k,v in report.items()if k not in ['delta_map','deltas']},flush=True)
  key=f"{len(keep)}_{iteration}";(ROOT/f'round3_phase/segment_{key}.json').write_text(json.dumps(report,indent=2))
  (ROOT/'round3_phase/segment_recoding_summary.json').write_text(json.dumps(results,indent=2))
  if same and iteration>0:break
