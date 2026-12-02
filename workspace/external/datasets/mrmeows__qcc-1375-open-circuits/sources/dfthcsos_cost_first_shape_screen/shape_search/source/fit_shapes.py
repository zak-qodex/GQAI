"""Bounded cost-first fixed-Hamiltonian shape experiments.
Fits normalized real projectors and their coefficients jointly. This is not an
existence test. Failed runs are recorded as SEARCH_FAILED, never infeasibility.
Official numerical metric evaluations are NOT full circuit-verifier PASS lines.
"""
from __future__ import annotations
import argparse,json,time,sys,hashlib
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[1]
BASE=(ROOT/'compiler') if (ROOT/'compiler/official').is_dir() else ROOT.parent
OFF=BASE/'official'
sys.path[:0]=[str(OFF/'kickmix'),str(OFF),str(((ROOT/'compiler') if (ROOT/'compiler/source').is_dir() else ROOT.parent)/'source')]
from dfthcsos.verify import load_inputs,evaluate_words,passes_accuracy
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors,reconstruct_x,build_h1_prime,evaluate_dfthc_vectors
from rank_parity import canonical_gauge
from cost_scan import cost


def prepare():
    cache=ROOT/'run/target_pairs.npz';cache.parent.mkdir(parents=True,exist_ok=True)
    if cache.exists():return dict(np.load(cache,allow_pickle=False))
    inp=load_inputs(ROOT/'incumbent/dfthcsos/submission.npz');n=76
    ii,jj=np.tril_indices(n); mult=np.where(ii==jj,1.,np.sqrt(2.))
    K=inp.ref['tei'][ii[:,None],jj[:,None],ii[None,:],jj[None,:]].copy()
    sp=inp.S[ii,jj]; idp=(ii==jj).astype(float)
    K+=.5*(np.outer(sp,idp)+np.outer(idp,sp));K*=np.outer(mult,mult)
    eig,vec=la.eigh(K,check_finite=False,driver='evd')
    vals=eig[::-1].copy();vectors=vec[:,::-1].copy()
    raw=dict(np.load(ROOT/'incumbent/dfthcsos/submission.npz',allow_pickle=False));words=raw['angle_words'];decoded=reconstruct_u_vectors(words/128.,raw['tree_edges'])
    X=reconstruct_x(decoded[n:].reshape(inp.w.shape[0],inp.w.shape[1],n),inp.w)
    M=np.einsum('rc,rcpq->pq',inp.W,X,optimize=True)
    data=dict(K=K,vals=vals,vectors=vectors,ii=ii,jj=jj,mult=mult,M0=M,
       normK2=np.array(np.vdot(K,K)),ecore=inp.ref['ecore'])
    np.savez(cache,**data)
    spectral={str(k):float(np.sqrt(np.sum(np.minimum(eig,0.)**2)+np.sum(np.maximum(vals[k:],0.)**2))) for k in [285,289,290,300,304,312,320,480,600]}
    (ROOT/'results/target_spectrum.json').write_text(json.dumps(spectral,indent=2)+'\n')
    print(json.dumps({'reference_prepared':True,'spectrum':spectral}),flush=True)
    return data


def encode(vectors,edges,br):
    v=vectors.copy();theta=np.zeros((len(v),len(edges)))
    for k in range(len(edges)-1,-1,-1):
        p,q=edges[k];theta[:,k]=np.arctan2(v[:,q],v[:,p]);v[:,p]=np.hypot(v[:,p],v[:,q]);v[:,q]=0.
    words=np.rint(theta*(2**(br-1)/np.pi)).astype(np.int64)%(1<<br)
    return canonical_gauge(words,edges,br)[0]


class Fit:
    def __init__(self,R,B,C,ref):
        self.R,self.B,self.C=R,B,C;self.ref=ref;self.K=ref['K'];self.ii=ref['ii'];self.jj=ref['jj'];self.mult=ref['mult'];self.N=76
        self.nu=R*B*76;self.shape=(R,B,C)
    def init(self,seed=0):
        R,B,C=self.shape;M=len(self.ii);rng=np.random.default_rng(seed)
        L=R*C;ys=self.ref['vectors'][:,:L]*np.sqrt(np.maximum(self.ref['vals'][:L],0.))[None,:]
        u=np.zeros((R,B,76));w=np.zeros((R,B,C))
        for r in range(R):
            inds=np.arange(r,L,R);target=ys[:,inds]
            X=np.zeros((C,76,76));val=target.T/self.mult
            X[:,self.ii,self.jj]=val;X[:,self.jj,self.ii]=val
            S=np.einsum('cpq,crq->pr',X,X,optimize=True)
            _,orb=la.eigh(S,check_finite=False)
            if B<=76:u[r]=orb[:,-B:].T
            else:
                candidates=[orb.T]
                for k in range(min(C,8)):
                    ev,ec=la.eigh(X[k],check_finite=False);candidates.append(ec[:,np.argsort(-abs(ev))].T)
                cand=np.concatenate(candidates)
                pair=cand[:,self.ii]*cand[:,self.jj]*self.mult
                _,_,piv=la.qr(pair.T,pivoting=True,mode='economic',check_finite=False)
                u[r]=cand[piv[:B]]
            if seed:u[r]+=rng.normal(0,.01,size=u[r].shape);u[r]/=np.linalg.norm(u[r],axis=1,keepdims=True)
            P=(u[r,:,self.ii]*u[r,:,self.jj]).T if False else u[r][:,self.ii]*u[r][:,self.jj]*self.mult
            w[r]=la.lstsq(P.T,target,cond=1e-10,check_finite=False,lapack_driver='gelsy')[0]
        return np.concatenate([u.ravel(),w.ravel()])
    def unpack(self,x):
        raw=x[:self.nu].reshape(self.R,self.B,76);norm=np.linalg.norm(raw,axis=-1,keepdims=True)
        u=raw/norm;w=x[self.nu:].reshape(self.shape);return u,w,norm
    def value_grad(self,x):
        u,w,norm=self.unpack(x)
        P=(u[:,:,self.ii]*u[:,:,self.jj])*self.mult
        z=np.matmul(w.transpose(0,2,1),P)
        Y=z.reshape(self.R*self.C,-1).T
        KY=self.K@Y;G=Y.T@Y
        value=float(self.ref['normK2']+np.vdot(G,G)-2*np.vdot(Y,KY))
        gy=(4*(Y@G-KY)).T.reshape(self.R,self.C,-1)
        gw=np.matmul(P,gy.transpose(0,2,1))
        gp=np.matmul(w,gy)*self.mult
        gm=np.zeros((self.R,self.B,76,76));gm[:,:,self.ii,self.jj]=gp
        gu=np.einsum('rbpq,rbq->rbp',gm+gm.swapaxes(-1,-2),u,optimize=True)
        gu=(gu-u*np.sum(u*gu,axis=-1,keepdims=True))/norm
        return value,np.concatenate([gu.ravel(),gw.ravel()])
    def exact_error(self,x):
        u,w,_=self.unpack(x);P=(u[:,:,self.ii]*u[:,:,self.jj])*self.mult
        Y=np.matmul(w.transpose(0,2,1),P).reshape(self.R*self.C,-1).T
        return float(np.linalg.norm(Y@Y.T-self.K))
    def repair_coefficients(self,x,sweeps):
        u,w,_=self.unpack(x); P=(u[:,:,self.ii]*u[:,:,self.jj])*self.mult
        qs=[];rs=[];zs=[]
        for r in range(self.R):
            q,rr=la.qr(P[r].T,mode='economic',check_finite=False)
            if np.linalg.cond(rr)>1e12:raise ValueError('ill-conditioned projector QR')
            qs.append(q);rs.append(rr);zs.append(rr@w[r])
        qall=np.concatenate(qs,axis=1); gram=qall.T@qall
        target=qall.T@(self.K@qall)
        before=self.exact_error(x)
        for sweep in range(sweeps):
            for r in range(self.R):
                sl=slice(r*self.B,(r+1)*self.B);A=target[sl,sl].copy()
                for t in range(self.R):
                    if r==t:continue
                    y=gram[sl,t*self.B:(t+1)*self.B]@zs[t];A-=y@y.T
                val,vec=la.eigh((A+A.T)*.5,check_finite=False)
                keep=min(self.C,self.B);z=np.zeros((self.B,self.C))
                z[:,:keep]=vec[:,-keep:]*np.sqrt(np.maximum(val[-keep:],0.))[None,:]
                zs[r]=z
        neww=np.stack([la.solve_triangular(rs[r],zs[r],check_finite=False) for r in range(self.R)])
        out=np.concatenate([u.ravel(),neww.ravel()]);after=self.exact_error(out)
        if after>before+1e-7:raise ValueError(('nonmonotonic exact coefficient repair',before,after))
        print(json.dumps({'coefficient_sweeps':sweeps,'before':before,'after':after}),flush=True)
        return out

    def parameters(self,x,br,inp):
        u,w,_=self.unpack(x);raw=dict(np.load(ROOT/'incumbent/dfthcsos/submission.npz',allow_pickle=False));edge=raw['tree_edges']
        q=encode(u.reshape(-1,76),edge,br);ud=reconstruct_u_vectors(q/(2**(br-1)),edge).reshape(u.shape)
        X=reconstruct_x(ud,w);Y=X[:,:,self.ii,self.jj].reshape(-1,len(self.ii)).T*self.mult[:,None]
        M=self.ref['M0'][self.ii,self.jj]*self.mult
        # Preserve the old one-body moment as closely as possible without allowing
        # the ill-conditioned transport to create enormous identity offsets.
        left,sv,right=la.svd(Y,full_matrices=False,check_finite=False)
        rhs=left.T@M
        cap=float(np.linalg.norm(inp.W))
        def sol(reg):return (sv*rhs/(sv*sv+reg))
        lo,hi=0.,max(float(sv[0]**2),1.)
        while np.linalg.norm(sol(hi))>cap:hi*=2
        for _ in range(70):
            mid=(lo+hi)/2
            if np.linalg.norm(sol(mid))>cap:lo=mid
            else:hi=mid
        offsets=(right.T@sol(hi)).reshape(self.R,self.C)
        h1=build_h1_prime(inp.ref['h1_thc'],inp.S,inp.beta_1,inp.ref['electrons'],offsets,X)
        _,v=la.eigh(h1,check_finite=False);one=encode(v.T,edge,br)
        p={k:a.copy() for k,a in raw.items()}
        p.update(U=ud,W=w.copy(),H2_I=offsets+w.sum(axis=1),angle_words=np.concatenate([one,q]),brot=np.array(br,dtype=np.int64))
        for key in ['H1_I','Hsym_lower','tree_edges']:
            assert p[key].dtype==raw[key].dtype and p[key].tobytes()==raw[key].tobytes()
        return p


def main():
    a=argparse.ArgumentParser();a.add_argument('--shape',type=int,nargs=3,required=True);a.add_argument('--steps',type=int,default=150)
    a.add_argument('--repair-sweeps',type=int,default=0);a.add_argument('--seconds',type=float,default=45);a.add_argument('--seed',type=int,default=0);a.add_argument('--resume',action='store_true');a.add_argument('--evaluate',action='store_true')
    args=a.parse_args();R,B,C=args.shape
    ref=prepare();fit=Fit(R,B,C,ref);out=ROOT/f'run/fit_R{R}_B{B}_C{C}_s{args.seed}';out.mkdir(exist_ok=True)
    checkpoint=out/'checkpoint.npz'
    if args.resume and checkpoint.exists():x=np.load(checkpoint)['x'].copy();hist=json.loads((out/'history.json').read_text())
    else:x=fit.init(args.seed);hist=[]
    if args.repair_sweeps:x=fit.repair_coefficients(x,args.repair_sweeps)
    f0,g=fit.value_grad(x);rng=np.random.default_rng(21);d=rng.normal(size=x.shape);d/=np.linalg.norm(d);eps=1e-5
    fd=(fit.value_grad(x+eps*d)[0]-fit.value_grad(x-eps*d)[0])/(2*eps);analytic=float(g@d)
    if abs(fd-analytic)>1e-5*max(1,abs(fd),abs(analytic)):raise ValueError(('gradient check',fd,analytic))
    best=[f0,x.copy()];nfev=[0];it=[0];start=time.monotonic()
    def fun(xx):
        val,gg=fit.value_grad(xx);nfev[0]+=1
        if val<best[0]:best[:]=[val,xx.copy()]
        return val,gg
    class TimeStop(Exception):pass
    def callback(xx):
        it[0]+=1
        if it[0]%10==0:
            rec=dict(iteration=len(hist)*10,error2=float(np.sqrt(max(best[0],0))),segment_iteration=it[0],seconds=time.monotonic()-start)
            hist.append(rec);print(json.dumps(rec),flush=True)
            ub,wb,_=fit.unpack(best[1]);np.savez(checkpoint,x=best[1],U=ub,W=wb)
            (out/'history.json').write_text(json.dumps(hist,indent=2)+'\n')
        if time.monotonic()-start>args.seconds:raise TimeStop()
    try:
        opt=minimize(fun,x,jac=True,method='L-BFGS-B',callback=callback,options=dict(maxiter=args.steps,maxls=25,maxcor=20,ftol=1e-14,gtol=1e-9))
        termination=str(opt.message)
    except TimeStop:termination='bounded wall-time checkpoint'
    x=best[1];u,w,_=fit.unpack(x);exact=fit.exact_error(x)
    np.savez(checkpoint,x=x,U=u,W=w)
    (out/'history.json').write_text(json.dumps(hist,indent=2)+'\n')
    summary=dict(status='SEARCH_CHECKPOINT_NOT_VERIFIED',shape=[R,B,C],seed=args.seed,
       initialization='fixed-target PSD square factors; per-block common orbital-subspace initialization',
       initial_continuous_error2=float(np.sqrt(max(f0,0))),continuous_error2=exact,iterations=it[0],objective_evaluations=nfev[0],
       termination=termination,gradient_fd=fd,gradient_analytic=analytic,seconds=time.monotonic()-start,
       cost_first_budgets={str(b):cost(R,B,C,b) for b in (7,8)},feasibility_proven=False)
    if args.evaluate:
        inp=load_inputs(ROOT/'incumbent/dfthcsos/submission.npz')
        for br in (7,8):
            params=fit.parameters(x,br,inp);local=load_inputs(params)
            metrics=evaluate_words(local,params['angle_words'],params['tree_edges'],brot=br)
            budget=cost(R,B,C,br)
            c=float(metrics['lambda_eff'])*budget['T_budget']*budget['Q']
            summary[f'encoded_{br}bit']=dict(status='OFFICIAL_METRIC_SCREEN_ONLY',metrics=metrics,
                passes_accuracy=passes_accuracy(metrics),cost_budget=c,ratio_budget=3_355_599_588.3155365/c,
                lambda_budget_pass=bool(metrics['lambda_eff']<=budget['lambda_req']),
                cost_is_not_measured_circuit_score=True)
            np.savez(out/f'candidate_{br}bit_NOT_VERIFIED.npz',**params)
    (out/'result.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
