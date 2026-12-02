"""Fit quadratic64 with an affine C2 interpolator on coarser segments.
A small slope S generates K2=base-sum sign(address_bit)*round(S/2^k).
K1,K0 are separately tuned for every main segment.
"""
import argparse,json,math,time
from pathlib import Path
import numpy as np
from cubic_model import Config,rd,pipeline

def fit_given_k2(cfg,e,a,k2,span=6):
    d=np.arange(1<<cfg.db,dtype=np.int64);sig=[2*((d>>i)&1)-1 for i in range(cfg.db)]
    lo=1+a*2.**-cfg.addr;h=((1<<cfg.db)-1)*2.**-22;mid=lo+h;scale=2.**((e-1)/2);v=scale/math.sqrt(mid)
    D=5*v/(16*mid**3);k1=round((v/(2*mid)+.75*D*h*h)*2**cfg.f1)
    ks=np.arange(k1-span,k1+span+1,dtype=np.int64)
    correction=np.zeros_like(d)
    for i in reversed(range(cfg.db)):correction+=sig[i]*rd(k2,cfg.f2+22-i-cfg.f1)
    r1=ks[:,None]-correction[None,:];q=np.zeros_like(r1)
    for i in reversed(range(cfg.db)):q+=sig[i][None,:]*rd(r1,cfg.f1+22-i-cfg.fy)
    target=scale/np.sqrt(lo+d*2.**-21)*2**cfg.fy;z=target[None,:]+q
    mids=np.rint((z.min(axis=1)+z.max(axis=1))/2+(2**cfg.gy-1)/2).astype(np.int64)
    best=(1e99,0,0,0)
    for offset in range(-(1<<cfg.gy)-1,(1<<cfg.gy)+2):
        k0=mids+offset;y=((k0[:,None]-q)>>cfg.gy)<<cfg.gy;errs=np.max(np.abs(y-target)/target,axis=1);idx=int(np.argmin(errs))
        if errs[idx]<best[0]:best=(float(errs[idx]),int(ks[idx]),int(k0[idx]),idx)
    err,k1,k0,idx=best
    return err,[0,k2,k1,k0],{'r2':[k2,k2],'r1':[int(r1[idx].min()),int(r1[idx].max())],'q':[int(q[idx].min()),int(q[idx].max())]}

def main(cfg,g,out,count=None,span=6,guard=0):
    groupn=1<<g;ng=1<<(cfg.addr-g);rows=[];ranges=[];ct=[];worst=0;t0=time.monotonic()
    for idx in range(2*ng if count is None else count):
        e,coarse=divmod(idx,ng);mid=1+(coarse+.5)/ng;scale=2.**((e-1)/2);v=scale/math.sqrt(mid)
        base=round(3*v/(8*mid**2)*2**(cfg.f2+guard));S=round(15*v/(16*mid**3)*2**(cfg.f2+guard+g-cfg.addr-2))
        cache={};best=(1e99,)
        for slope in range(max(0,S-3),S+4):
            shifts=[rd(slope,g-1-j) for j in range(g)]
            for b in range(base-5,base+6):
                k2s=[(b-sum((2*((k>>j)&1)-1)*shifts[j] for j in range(g)))>>guard for k in range(groupn)]
                vals=[]
                for k,k2 in enumerate(k2s):
                    key=k,k2
                    if key not in cache:cache[key]=fit_given_k2(cfg,e,coarse*groupn+k,k2,span)
                    vals.append(cache[key])
                    if vals[-1][0]>best[0]:break
                if len(vals)==groupn:
                    err=max(v[0] for v in vals)
                    if err<best[0]:best=(err,b,slope,k2s,vals)
        err,b,slope,k2s,vals=best;ct.append([b,slope]);worst=max(worst,err)
        for val in vals:rows.append(val[1]);ranges.append(val[2])
        print('group',idx+1,'error',err*2**24,'worst',worst*2**24,'base,slope',b,slope,'eval',len(cache),'seconds',time.monotonic()-t0,flush=True)
        Path(out).write_text(json.dumps({'config':cfg.__dict__,'group_bits':g,'guard':guard,'curvature_rows':ct,'rows':rows,'ranges':ranges,'worst_ratio':worst*2**24},indent=2))
    print('RESULT',worst*2**24,flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--config',default='6,6,11,20,29,1,2');ap.add_argument('--group-bits',type=int,default=2);ap.add_argument('--guard',type=int,default=0);ap.add_argument('--count',type=int);ap.add_argument('--span',type=int,default=6);ap.add_argument('--out',default='radical_newton/compressed_tables.json');a=ap.parse_args();main(Config(*map(int,a.config.split(','))),a.group_bits,a.out,a.count,a.span,a.guard)
