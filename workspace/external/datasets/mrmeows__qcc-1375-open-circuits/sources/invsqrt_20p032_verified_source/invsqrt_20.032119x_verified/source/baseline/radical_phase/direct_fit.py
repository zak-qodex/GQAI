"""Fit the unsigned outer-product variant of the public centered Horner model.

Exploratory generator; it does not change any verified submission.  The fitted
model is K0/2**f0 - R*d/2**(f1+21), where R is the exact rounded signed-digit
inner Horner word.  It deliberately has no final output accumulator.
"""
from pathlib import Path
import argparse, json, math, sys
import numpy as np

PUBLIC = Path('/workspace/scratch/b26f077034c5/invsqrt_work/public_modules')
sys.path.insert(0, str(PUBLIC))
import signed_digit_lab as A

def fit(f2=10, f1=20, f0=29, drop2=()):
    cfg=A.Cfg(f2,f1,f0,0,drop2)
    d=np.arange(1<<14,dtype=np.int64)
    out=[]; worst=0.; detail=[]
    for e in range(2):
        scale=2**((e-1)/2)
        for a in range(128):
            lo=1+a/128; mid=lo+((1<<14)-1)/2**22
            coef=A.fitc(lo,lo+1/128,mid,scale,iters=40)
            target=scale/np.sqrt(lo+d*2.**-21)
            c2=float(coef[2]); c1=-float(coef[1])+c2*((1<<14)-1)/2**22
            k2c=round(c2*2**f2); k1c=round(c1*2**f1)
            best=None
            for k2 in range(k2c-2,k2c+3):
                r0=np.full_like(d,k1c)
                for i in cfg.rrow_list():
                    r0-=(2*((d>>i)&1)-1)*A.rd(k2,cfg.sh2[i])
                for dk1 in range(-6,7):
                    r=r0+dk1
                    p=r*d*2.**(-f1-21)
                    centered=(target+p)*2**f0
                    midk0=(float(centered.min())+float(centered.max()))/2
                    for k0 in range(math.floor(midk0)-1,math.ceil(midk0)+2):
                        err=float(np.max(np.abs(k0*2.**-f0-p-target)/target))
                        if best is None or err<best[0]:
                            best=(err,k2,k1c+dk1,k0,int(r.min()),int(r.max()))
            assert best is not None
            out.append(list(best[1:4])); detail.append([e,a,best[0]*2**24,best[4],best[5]])
            worst=max(worst,best[0])
        print('e',e,'worst_error/tol',worst*2**24,flush=True)
    return {'config':{'f2':f2,'f1':f1,'f0':f0,'drop2':list(drop2)},
            'rows':out,'normalized_worst_error_over_tolerance':worst*2**24,
            'detail':detail}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('output',type=Path)
    ap.add_argument('--f2',type=int,default=10);ap.add_argument('--f1',type=int,default=20)
    ap.add_argument('--f0',type=int,default=29)
    args=ap.parse_args()
    v=fit(args.f2,args.f1,args.f0)
    args.output.write_text(json.dumps(v,indent=2))
    print(json.dumps({k:v for k,v in v.items() if k not in ('rows','detail')},indent=2))
