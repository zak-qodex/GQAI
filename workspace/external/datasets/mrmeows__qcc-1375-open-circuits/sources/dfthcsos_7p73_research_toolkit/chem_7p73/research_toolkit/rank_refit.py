"""Rank-compressed chemistry refit; full-H constraints, fixed integer angle table.
New contribution: protected-offset pair coalescence followed by a bounded
physical refit. The original quantum lookup circuits are unchanged.
"""
import os,sys,json,time,argparse
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='6',OPENBLAS_NUM_THREADS='6',MKL_NUM_THREADS='6')
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'upstream'))
import numpy as np, torch
from scipy.optimize import linear_sum_assignment
import dft_eval as de
from qat import Problem
torch.set_num_threads(6);torch.backends.cuda.matmul.allow_tf32=True;torch.set_float32_matmul_precision('high')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--steps',type=int,default=8000);ap.add_argument('--lr',type=float,default=1e-4)
    ap.add_argument('--cap',type=float,default=.01990);ap.add_argument('--leak',type=float,default=.2)
    ap.add_argument('--mode',choices=['recover','constrained'],default='recover')
    args=ap.parse_args();torch.manual_seed(20261026);np.random.seed(20261026)
    a=np.load(args.input,allow_pickle=False);p={k:np.array(a[k]) for k in a.files}
    w0,o0=de.native(p);R,B,C=w0.shape;words=p['angle_words'];edges=p['tree_edges'];brot=int(p['brot'])
    P=Problem(edges);il=P.il;cw=P.cw.cpu().numpy()
    u=de.decode(words[76:],edges,brot).reshape(R,B,76);M=u[:,:,il[0]]*u[:,:,il[1]]*cw
    A0=np.einsum('rbc,rbp->rcp',w0,M).reshape(R*C,-1)
    d64=torch.tensor(A0,dtype=torch.float64,device='cuda');res0=(d64.T@d64-P.Tp).float().detach();a0=d64.float();del d64
    K=M@M.swapaxes(1,2);ev,V=np.linalg.eigh(K);floor=np.maximum(ev[:,-1:]*1e-5,1e-8)
    invroot=(V/np.sqrt(np.maximum(ev,floor))[:,None,:])@V.swapaxes(1,2)
    F=torch.tensor(invroot@M,dtype=torch.float32,device='cuda');T=torch.tensor(invroot,dtype=torch.float32,device='cuda')
    wb=torch.tensor(w0,dtype=torch.float32,device='cuda');o=torch.tensor(o0,dtype=torch.float32,device='cuda')
    od=torch.tensor(o0,dtype=torch.float64,device='cuda');on=(o*o).sum(1)
    h0=de.h1_prime(w0,o0,de.dm.reconstruct_x(u,w0));ht=torch.tensor(h0,dtype=torch.float64,device='cuda')
    q=torch.tensor(de.decode(words[:76],edges,brot),dtype=torch.float64,device='cuda')
    vals0,vecs0=np.linalg.eigh(h0);ri,ci=linear_sum_assignment(-abs(q.cpu().numpy()@vecs0))
    perm=torch.tensor(ci[np.argsort(ri)],device='cuda')
    base=de.evaluate(words,w0,o0,edges,brot);gap0=base['E_gap'];neg0=float(abs(vals0).sum()-vals0.sum())
    il0=torch.tensor(il[0],device='cuda');il1=torch.tensor(il[1],device='cuda');cwt=torch.tensor(cw,dtype=torch.float64,device='cuda')
    var=torch.zeros_like(wb,requires_grad=True);opt=torch.optim.Adam([var],lr=args.lr)
    best_e=1e9;best_feas=1e9;state_min=None;state_feas=None;history=[];t0=time.time()
    for step in range(args.steps+1):
        parallel=(torch.einsum('rbc,rc->rb',var,o)/on[:,None])[:,:,None]*o[:,None,:]
        z=var-(1-args.leak)*parallel
        da=torch.einsum('rbc,rbp->rcp',z,F).reshape(R*C,-1)
        cross=a0.T@da;res=res0+cross+cross.T+da.T@da
        e2=torch.linalg.norm(res)
        w=wb+torch.einsum('rab,rbc->rac',T,z)
        dh=-(da.reshape(R,C,-1).double()*od[:,:,None]).sum((0,1))/cwt
        mat=torch.zeros((76,76),dtype=torch.float64,device='cuda');mat[il0,il1]=dh
        mat=mat+mat.T-torch.diag(torch.diag(mat))
        h1=ht+mat;vals=torch.linalg.eigvalsh(h1)
        recon=(q.T*vals[perm])@q;e1=torch.linalg.norm(recon-h1)
        lam1=vals.abs().sum();lam2=.25*((w.abs().sum(1)+(o+w.sum(1)).abs())**2).sum()
        gap=gap0+(lam1-vals.sum())-neg0;Lam=lam1+lam2
        leff=torch.sqrt(torch.clamp(gap*(2*Lam-gap),min=1e-12))
        e2f=float(e2.detach());e1f=float(e1.detach());lf=float(leff.detach())
        if e2f<best_e:
            best_e=e2f
            if step%10==0:state_min=w.detach().cpu().numpy().astype(np.float64)
        feasible=e2f<=args.cap and e1f<=args.cap and float(gap.detach())>=de.GAP_FLOOR+.0005
        if feasible and lf<best_feas:
            best_feas=lf;state_feas=w.detach().cpu().numpy().astype(np.float64)
        first=step < int(.75*args.steps) or state_feas is None
        if args.mode=='constrained':
            mu=1e5*(10**min(2,step//max(1,args.steps//3)))
            loss=.01*torch.log(leff)+mu*(torch.relu(e2-args.cap).square()+torch.relu(e1-args.cap).square()+torch.relu(de.GAP_FLOOR+.001-gap).square())
        elif first:
            loss=e2.square()+10*torch.relu(e1-args.cap).square()+1e-8*lam2+100*torch.relu(de.GAP_FLOOR+.001-gap).square()
        else:
            loss=.01*torch.log(leff)+1e6*(torch.relu(e2-args.cap).square()+torch.relu(e1-args.cap).square()+torch.relu(de.GAP_FLOOR+.001-gap).square())
        if step%500==0 or step==args.steps:
            row={'step':step,'e1_mHa':e1f*1000,'e2_mHa':e2f*1000,'lambda_eff':lf,'best_e2_mHa':best_e*1000,'best_feasible_lambda':best_feas if state_feas is not None else None,'seconds':time.time()-t0}
            history.append(row);print(json.dumps(row),flush=True)
        if step==args.steps:break
        opt.zero_grad();loss.backward();opt.step()
        if step in [args.steps//2,args.steps*3//4,args.steps*9//10]:
            for g in opt.param_groups:g['lr']*=.4
    chosen=state_feas if state_feas is not None else state_min
    m=de.evaluate(words,chosen,o0,edges,brot)
    out=dict(p,W=chosen,H2_I=o0+chosen.sum(axis=1))
    args.output.parent.mkdir(parents=True,exist_ok=True);np.savez(args.output,**out)
    report={'C':C,'baseline':base,'result':m,'native_accuracy_pass':de.ok(m),'history':history,'steps':args.steps,'leak':args.leak}
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2))
    print('FINAL',json.dumps(m),'PASS',de.ok(m),flush=True)
if __name__=='__main__':main()

