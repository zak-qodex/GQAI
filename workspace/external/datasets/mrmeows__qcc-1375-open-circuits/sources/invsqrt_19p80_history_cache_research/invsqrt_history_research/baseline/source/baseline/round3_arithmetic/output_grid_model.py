"""Integer Horner fit for uniform output-space inverse-root centers.
The normalizer's (e,m) uses m=2^21*M, y=2^((e-1)/2)/sqrt(M).
Index j=floor(256*y), and the accumulator constant is (j+.5)/256 plus
only a small signed grid/fit correction. The exactj256 point usesbase1.
"""
from pathlib import Path
import sys,math,json,argparse,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'radical_linear'));sys.path.insert(0,str(ROOT/'official/kickmix'))
import reference_arithmetic as A

def rd(v,s):
 if s<=0:return v<<(-s)
 return (v>>s)+((v>>(s-1))&1)

def fit(e,j,f2,f1,fy,gy,span=4):
 num=1<<(36+e);lo=max(1<<21,num//((j+1)**2)+1);hi=min((1<<22)-1,num//(j*j))
 if lo>hi:return None
 m=np.arange(lo,hi+1,dtype=np.int64);scale=2.**((e-1)/2);base=(j+.5)/256 if j<256 else 1.
 ideal=(scale/base)**2*(1<<21);mc=round(ideal+.5);mid=(mc-.5)/(1<<21);d=m-mc+(1<<15)
 assert d.min()>=0 and d.max()<1<<16,(e,j,int(d.min()),int(d.max()),lo,hi,mc)
 target=scale/np.sqrt(m.astype(float)/(1<<21));tgt=target*(1<<fy);sig=[2*((d>>i)&1)-1 for i in range(16)]
 if lo==hi:
  return dict(e=e,j=j,lo=lo,hi=hi,mc=mc,K0=round(float(tgt[0])),K1=0,K2=0,error=0.,delta_width=16,base=base,K0_offset=round(float(tgt[0])-base*(1<<fy)))
 coeff=A.fitc(lo/(1<<21),hi/(1<<21),mid,scale,iters=30)
 k2c=round(coeff[2]*(1<<f2));k1c=round(-coeff[1]*(1<<f1));best=None
 for k2 in range(k2c-1,k2c+2):
  curv=np.zeros_like(d)
  for i in reversed(range(16)):
   sh=f2+22-i-f1
   curv+=sig[i]*rd(k2,sh)
  for k1 in range(k1c-span,k1c+span+1):
   R=k1-curv;Q=np.zeros_like(d)
   for i in reversed(range(16)):
    sh=f1+22-i-fy
    Q+=sig[i]*rd(R,sh)
   z=tgt+Q;k0mid=round((float(z.min())+float(z.max()))/2+((1<<gy)-1)/2)
   for k0 in range(k0mid-(1<<gy)-1,k0mid+(1<<gy)+2):
    Y=((k0-Q)>>gy)<<gy;er=float(np.max(np.abs(Y-tgt)/tgt))*(1<<24)
    if best is None or er<best['error']:
     best=dict(e=e,j=j,lo=lo,hi=hi,mc=mc,K0=k0,K1=k1,K2=k2,error=er,delta_width=16,base=base,K0_offset=round(k0-base*(1<<fy)),Rrange=[int(R.min()),int(R.max())],Qrange=[int(Q.min()),int(Q.max())])
 return best

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--config',default='12,20,30,1');ap.add_argument('--probe',action='store_true');ap.add_argument('--output',default='round3_arithmetic/output_grid_tables.json');args=ap.parse_args();cfg=list(map(int,args.config.split(',')));rows=[];start=time.time()
 points=[(0,j) for j in range(128,182)]+[(1,j) for j in range(181,257)]
 if args.probe:points=[(0,128),(0,129),(0,150),(0,181),(1,181),(1,182),(1,255),(1,256)]
 for e,j in points:
  r=fit(e,j,*cfg);assert r is not None;rows.append(r);print(e,j,'error',r['error'],'K0diff',r['K0_offset'],'seconds',time.time()-start,flush=True)
  Path(args.output).write_text(json.dumps(dict(config=cfg,rows=rows,worst_ratio=max(x['error'] for x in rows),points_checked=sum(x['hi']-x['lo']+1 for x in rows),probe=args.probe),indent=2))
 print('DONE',max(x['error'] for x in rows),len(rows),flush=True)
