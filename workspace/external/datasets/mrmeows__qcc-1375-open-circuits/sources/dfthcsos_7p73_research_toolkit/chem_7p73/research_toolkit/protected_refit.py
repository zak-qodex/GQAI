"""GPU refit of coalesced ensembles with an exactly protected one-body contraction."""
import os,sys,json,time,argparse
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='6',OPENBLAS_NUM_THREADS='6',MKL_NUM_THREADS='6')
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'upstream'))
import numpy as np
import torch
import dft_eval as de
from qat import Problem
torch.set_num_threads(6);torch.backends.cuda.matmul.allow_tf32=True
torch.set_float32_matmul_precision('high')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--steps',type=int,default=1500);ap.add_argument('--lr',type=float,default=3e-4)
    ap.add_argument('--cap',type=float,default=.01985);ap.add_argument('--log',type=int,default=100)
    args=ap.parse_args();np.random.seed(20261026);torch.manual_seed(20261026)
    z=np.load(args.input,allow_pickle=False);p={k:np.array(z[k]) for k in z.files}
    w0,o0=de.native(p);R,B,C=w0.shape;words=p['angle_words'];brot=int(p['brot']);edges=p['tree_edges']
    P=Problem(edges);u=de.decode(words[76:],edges,brot).reshape(R,B,76)
    il=P.il;M=u[:,:,il[0]]*u[:,:,il[1]]*P.cw.cpu().numpy()
    A0=np.einsum('rbc,rbp->rcp',w0,M).reshape(R*C,-1)
    base64=torch.tensor(A0,dtype=torch.float64,device='cuda')
    residual=(base64.T@base64-P.Tp).float().detach()
    a0=base64.float().detach();del base64
    # Whitening is only a numerical parameterization, never a submitted change.
    K=M@M.swapaxes(1,2);ev,V=np.linalg.eigh(K)
    floor=np.maximum(ev[:,-1:]*1e-5,1e-8)
    invroot=(V/np.sqrt(np.maximum(ev,floor))[:,None,:])@V.swapaxes(1,2)
    feature=np.einsum('rab,rbp->rap',invroot,M)
    F=torch.tensor(feature,dtype=torch.float32,device='cuda')
    T=torch.tensor(invroot,dtype=torch.float32,device='cuda')
    wbase=torch.tensor(w0,dtype=torch.float32,device='cuda')
    off=torch.tensor(o0,dtype=torch.float32,device='cuda');norm=(off*off).sum(1)
    var=torch.zeros_like(wbase,requires_grad=True)
    opt=torch.optim.Adam([var],lr=args.lr)
    baseline=de.evaluate(words,w0,o0,edges,brot)
    h1l=baseline['Lambda']-.25*np.sum((np.abs(w0).sum(1)+np.abs(o0+w0.sum(1)))**2)
    gap=baseline['E_gap'];best_e=1e9;best_feasible=None;best_state=None;best_min_state=None;history=[]
    t0=time.time()
    for step in range(args.steps+1):
        z=var-(torch.einsum('rbc,rc->rb',var,off)/norm[:,None])[:,:,None]*off[:,None,:]
        da=torch.einsum('rbc,rbp->rcp',z,F).reshape(R*C,-1)
        cross=a0.T@da
        res=residual+cross+cross.T+da.T@da
        e2sq=res.square().sum();e=torch.sqrt(e2sq)
        w=wbase+torch.einsum('rab,rbc->rac',T,z)
        lam2=.25*((w.abs().sum(1)+(off+w.sum(1)).abs())**2).sum()
        leff=torch.sqrt(gap*(2*(h1l+lam2)-gap))
        ei=float(e);li=float(leff)
        if ei<best_e:
            best_e=ei
            if step%10==0 or step==args.steps:best_min_state=w.detach().cpu().numpy().astype(np.float64)
        if ei<=args.cap and (best_feasible is None or li<best_feasible):
            best_feasible=li;best_state=w.detach().cpu().numpy().astype(np.float64)
        # First recover accuracy, then spend spare error on normalization.
        if step < args.steps//2:
            loss=e2sq+1e-8*lam2
        else:
            loss=1e3*torch.relu(e-args.cap).square()+1e-4*lam2
        if step%args.log==0 or step==args.steps:
            row={'step':step,'e2_mHa':ei*1000,'lambda_eff':li,'best_e2_mHa':best_e*1000,'best_feasible_lambda':best_feasible,'seconds':time.time()-t0}
            history.append(row);print(json.dumps(row),flush=True)
        if step==args.steps:break
        opt.zero_grad();loss.backward();opt.step()
        if step in [args.steps//2,args.steps*3//4]:
            for group in opt.param_groups:group['lr']*=.35
    chosen=best_state if best_state is not None else best_min_state
    # Restore the exact float64 affine constraint after float32 optimization.
    target=np.einsum('rbc,rc->rb',w0,o0)
    chosen+=(target-np.einsum('rbc,rc->rb',chosen,o0))[:,:,None]*o0[:,None,:]/np.sum(o0**2,axis=1)[:,None,None]
    m=de.evaluate(words,chosen,o0,edges,brot)
    drift=float(abs(np.einsum('rbc,rc->rb',chosen,o0)-target).max())
    assert drift<1e-10
    out=dict(p,W=chosen,H2_I=o0+chosen.sum(axis=1))
    args.output.parent.mkdir(parents=True,exist_ok=True);np.savez(args.output,**out)
    report={'input':str(args.input),'C':C,'baseline':baseline,'result':m,'native_accuracy_pass':de.ok(m),'one_body_contraction_max_drift':drift,'steps':args.steps,'history':history}
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2))
    print('FINAL',json.dumps(report['result']),'PASS',report['native_accuracy_pass'],flush=True)
if __name__=='__main__':main()

