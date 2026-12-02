from pathlib import Path
import numpy as np,json,time,math
from scipy.optimize import linprog
R=Path(__file__).resolve().parents[1];z=np.load(R/'phase.npz');old=z['bits'];err=z['err'];tol=z['tol'].astype(np.int64);rots=json.loads((R/'phase_rots.json').read_text());theta=np.array([((int(r['units'])+(1<<63))%(1<<64))-(1<<63)for r in rots],np.int64)
out=R/'merged';out.mkdir(exist_ok=True)
def fit(e,tol,M,free):
 scale=2.**28;n=len(e);e=e/scale;t=tol/scale;active=set(np.linspace(0,n-1,2048,dtype=int));active.update(np.argpartition(t-np.abs(e),2048)[:2048]);k=len(free)
 for it in range(32):
  ix=np.array(sorted(active));F=M[ix][:,free].astype(float);A=np.vstack([np.c_[F,np.ones(len(ix))],np.c_[-F,np.ones(len(ix))]]);rhs=np.r_[t[ix]-e[ix],t[ix]+e[ix]]
  opt=linprog(np.r_[np.zeros(k),-1.],A_ub=A,b_ub=rhs,bounds=[(-2.**18,2.**18)]*k+[(None,None)],method='highs')
  if not opt.success:raise ValueError(opt.message)
  d=opt.x[:k];margin=opt.x[-1];slack=np.empty(n)
  for s in range(0,n,100000):
   end=min(n,s+100000);slack[s:end]=t[s:end]-np.abs(e[s:end]+M[s:end][:,free].astype(float)@d)
  worst=slack.min();print(' ITER',it,len(active),'model',margin*scale,'actual',worst*scale,flush=True)
  if worst>=margin-1e-7:break
  active.update(np.argpartition(slack,500)[:500])
 dd=np.rint(d*scale).astype(np.int64);e_int=np.rint(e*scale).astype(np.int64)
 for s in range(0,n,100000):
  end=min(n,s+100000);e_int[s:end]+=M[s:end][:,free].astype(np.int64)@dd
 slack=tol-np.abs(e_int);return dd,int(slack.min()),float(np.max(np.abs(e_int)/tol)),int(np.argmin(slack))+1
for k in [1,2,3,4,5,6,7,8]:
 t0=time.monotonic();M=old.copy();removed=list(range(48-k,48));first=11-k;carry=np.zeros(len(M),np.uint8)
 for j in range(first,19):
  a=old[:,j];b=old[:,j+37]if j<=10 else np.zeros(len(M),np.uint8);M[:,j]=a^b^carry;carry=(a&b)^(a&carry)^(b&carry)
 assert not carry.any()
 e=err.copy();deltas={}
 for j in range(first,19):
  diff=M[:,j]^old[:,j]
  if diff.any():deltas[j]=dict(support=int(diff.sum()),max_x=int(np.flatnonzero(diff)[-1])+1);e+=(M[:,j].astype(np.int64)-old[:,j].astype(np.int64))*theta[j]
 for j in removed:e-=old[:,j].astype(np.int64)*theta[j];M[:,j]=0
 free=[j for j,r in enumerate(rots)if r['fine']and j not in removed]
 print('START',k,'rot',len(free),'delta',deltas,flush=True);d,m,w,wi=fit(e,tol,M,free);changes=np.zeros(len(rots),np.int64);changes[free]=d
 rec=dict(k=k,rotations=len(free),removed=removed,free=free,angle_deltas=changes.tolist(),deltas=deltas,minimum_margin=m,worst_error_over_tolerance=w,worst_margin_x=wi,seconds=time.monotonic()-t0)
 if m>0:rec['rotation_C']=(1+len(free)*(.56*math.log2(len(free)*2.**64/(math.pi*m))+5.3))/4
 (out/f'fit{k}.json').write_text(json.dumps(rec,indent=2));np.save(out/f'delta{k}.npy',M[:,:19]^old[:,:19]);print('DONE',rec,flush=True)
