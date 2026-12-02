"""Offset-preserving, physical-residual-guided ensemble coalescence.
New experiment by Vladislav Lavrentev; upstream factor: Michael Rustad.
A pair is rotated so its second identity offset is zero, then that column
is removed. This preserves the contracted one-body matrix and offset norm;
the two-body residual is evaluated exactly. The augmented L1-square cannot
increase under a single merge (triangle inequality + Cauchy-Schwarz).
No sampled quantum outcomes participate in candidate selection.
"""
import os,sys,json,time,argparse
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='6',OPENBLAS_NUM_THREADS='6',MKL_NUM_THREADS='6')
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'upstream'))
import numpy as np
import torch
import dft_eval as de
from qat import Problem
from dfthcsos.verify import heuristic_costs
torch.set_num_threads(6)
torch.backends.cuda.matmul.allow_tf32=True
torch.set_float32_matmul_precision('high')

def merge_group(w,off,A,residual):
    C=len(off);ii,jj=torch.triu_indices(C,C,1,device='cuda')
    a=off[ii];b=off[jj];den=torch.sqrt(a*a+b*b)
    a=torch.where(den>1e-20,a/den,torch.ones_like(a))
    b=torch.where(den>1e-20,b/den,torch.zeros_like(b))
    z=(-b[:,None]*A[ii]+a[:,None]*A[jj]).to(torch.float32)
    R=residual.to(torch.float32)
    rz=z@R
    change=-2*(rz*z).sum(1)+(z*z).sum(1).square()
    # Re-score the best shortlist in float64 before committing a merge.
    ids=torch.topk(change,min(12,len(change)),largest=False).indices
    zd=(-b[ids,None]*A[ii[ids]]+a[ids,None]*A[jj[ids]])
    exact=-2*((zd@residual)*zd).sum(1)+(zd*zd).sum(1).square()
    t=int(ids[int(exact.argmin())]);i,j=int(ii[t]),int(jj[t])
    aa,bb=a[t],b[t]
    dropped=-bb*A[i]+aa*A[j]
    nw=w.clone();no=off.clone()
    nw[i]=aa*w[i]+bb*w[j];no[i]=torch.sqrt(off[i]**2+off[j]**2)
    keep=torch.arange(C,device='cuda')!=j
    nA=A.clone();nA[i]=aa*A[i]+bb*A[j]
    return nw[keep],no[keep],nA[keep],residual-torch.outer(dropped,dropped),{
      'pair':[i,j],'discarded_X_norm2':float((dropped*dropped).sum()),
      'predicted_e2_squared':float((residual-torch.outer(dropped,dropped)).square().sum())}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cycles',type=int,default=8)
    ap.add_argument('--input',type=Path,default=ROOT/'inputs/dfthc_r10_b129_c60_brot8.npz')
    args=ap.parse_args()
    z=np.load(args.input,allow_pickle=False);p={k:np.array(z[k]) for k in z.files}
    w0,o0=de.native(p);R,B,C=w0.shape;words=p['angle_words'];edges=p['tree_edges'];brot=int(p['brot'])
    prob=Problem(edges);u=de.decode(words[76:],edges,brot).reshape(R,B,76)
    il=prob.il;cw=prob.cw.cpu().numpy();M=u[:,:,il[0]]*u[:,:,il[1]]*cw
    Mt=torch.tensor(M,dtype=torch.float64,device='cuda')
    w=torch.tensor(w0.transpose(0,2,1),dtype=torch.float64,device='cuda')
    off=torch.tensor(o0,dtype=torch.float64,device='cuda')
    A=torch.einsum('rcb,rbp->rcp',w,Mt)
    residual=A.reshape(-1,A.shape[-1]).T@A.reshape(-1,A.shape[-1])-prob.Tp
    oldcontract=np.einsum('rbc,rc->rb',w0,o0)
    oldoffnorm=np.sum(o0**2,axis=1)
    baseline=de.evaluate(words,w0,o0,edges,brot)
    print('BASE',json.dumps(baseline),flush=True)
    rows=[];t0=time.time()
    for cycle in range(1,args.cycles+1):
        ws=[];os_=[];As=[];details=[]
        for r in range(R):
            nw,no,nA,residual,row=merge_group(w[r],off[r],A[r],residual)
            ws.append(nw);os_.append(no);As.append(nA);details.append(row)
        w=torch.stack(ws);off=torch.stack(os_);A=torch.stack(As)
        nw=w.cpu().numpy().transpose(0,2,1);no=off.cpu().numpy()
        nc=nw.shape[-1]
        m=de.evaluate(words,nw,no,edges,brot)
        h=heuristic_costs(76,R,B,nc,brot)
        invariants={'one_body_coefficient_max_drift':float(abs(np.einsum('rbc,rc->rb',nw,no)-oldcontract).max()),
                    'offset_norm2_max_drift':float(abs(np.sum(no**2,axis=1)-oldoffnorm).max()),
                    'lambda_eff_nonincreasing':bool(m['lambda_eff']<=baseline['lambda_eff']+1e-8)}
        assert invariants['one_body_coefficient_max_drift']<1e-10 and invariants['offset_norm2_max_drift']<1e-10
        assert invariants['lambda_eff_nonincreasing']
        row={'C':nc,'metrics':m,'invariants':invariants,'heuristic':h,'merges':details,
             'residual_e2_gpu':float(torch.linalg.norm(residual)),'wall_seconds':time.time()-t0}
        rows.append(row)
        out=dict(p,W=nw,H2_I=no+nw.sum(axis=1))
        np.savez(ROOT/f'runs/coalesced_C{nc}.npz',**out)
        print('MERGED',nc,json.dumps({'metrics':m,'invariants':invariants,'seconds':row['wall_seconds']}),flush=True)
    (ROOT/'runs/coalescence_survey.json').write_text(json.dumps({'baseline':baseline,'trials':rows},indent=2))
if __name__=='__main__':main()

