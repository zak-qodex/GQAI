"""A staged cubic residual expansion of a midpoint Newton seed.
All row operations match signed-digit, per-row rounded fixed point arithmetic.
Separate exploratory architecture; no changes to delivered circuit.
"""
from dataclasses import dataclass, asdict
from pathlib import Path
import argparse, json, math, time
import numpy as np

@dataclass(frozen=True)
class Config:
    addr: int = 6
    f3: int = 7
    f2: int = 12
    f1: int = 20
    fy: int = 29
    gy: int = 3
    degree: int = 3
    @property
    def db(self): return 21-self.addr

def rd(v, s):
    if s<0:return v<<-s
    return (v>>s)+((v>>(s-1))&1) if s else v

def pipeline(cfg, k3,k2,k1,d):
    r2=np.full_like(d,k2); r1=np.full_like(d,k1)
    for i in reversed(range(cfg.db)):
        sh=cfg.f3+22-i-cfg.f2
        r2-= (2*((d>>i)&1)-1)*rd(k3,sh)
    for i in reversed(range(cfg.db)):
        sh=cfg.f2+22-i-cfg.f1
        r1-= (2*((d>>i)&1)-1)*rd(r2,sh)
    q=np.zeros_like(d)
    for i in reversed(range(cfg.db)):
        sh=cfg.f1+22-i-cfg.fy
        q+= (2*((d>>i)&1)-1)*rd(r1,sh)
    return r2,r1,q

def fit_segment(cfg,e,a,search=2,passes=2):
    d=np.arange(1<<cfg.db,dtype=np.int64)
    lo=1+a*2.**(-cfg.addr)
    mid=lo+((1<<cfg.db)-1)*2.**-22
    scale=2.**((e-1)/2)
    v=scale/math.sqrt(mid)
    coeff=[round(5*v/(16*mid**3)*2**cfg.f3),round(3*v/(8*mid**2)*2**cfg.f2),round(v/(2*mid)*2**cfg.f1)]
    if cfg.degree==2:
        h=((1<<cfg.db)-1)*2.**-22
        E=35*v/(128*mid**4)
        coeff=[0,round((3*v/(8*mid**2)+E*h*h)*2**cfg.f2),round((v/(2*mid)+.75*5*v/(16*mid**3)*h*h)*2**cfg.f1)]
    target=scale/np.sqrt(lo+d*2.**-21)*2**cfg.fy
    def evaluate(ks,ret=False):
        r2,r1,q=pipeline(cfg,*ks,d)
        z=target+q
        k0mid=round((z.min()+z.max())/2+(2**cfg.gy-1)/2)
        best=(1e100,0)
        # Every residue mod 2^gy produces a distinct rounded staircase.
        for k0 in range(k0mid-(1<<cfg.gy),k0mid+(1<<cfg.gy)+1):
            y=((k0-q)>>cfg.gy)<<cfg.gy
            err=float(np.max(np.abs(y-target)/target))
            if err<best[0]:best=err,k0
        if ret:return best[0],list(ks)+[best[1]],{'r2':[int(r2.min()),int(r2.max())],'r1':[int(r1.min()),int(r1.max())],'q':[int(q.min()),int(q.max())]}
        return best[0]
    current=evaluate(coeff)
    for _ in range(passes):
        improved=False
        for j in ((2,1) if cfg.degree==2 else (2,1,0)):
            best=current,coeff[j]
            for delta in range(-search,search+1):
                if delta==0:continue
                trial=coeff.copy();trial[j]+=delta
                val=evaluate(trial)
                if val<best[0]:best=val,trial[j]
            if best[1]!=coeff[j]:improved=True
            current,coeff[j]=best
        if not improved:break
    return evaluate(coeff,True)

def build(cfg,search=2,passes=2,count=None):
    rows=[];ranges=[];worst=0; t0=time.monotonic()
    indices=range(2*(1<<cfg.addr)) if count is None else range(count)
    for index in indices:
        e,a=divmod(index,1<<cfg.addr)
        err,row,rng=fit_segment(cfg,e,a,search,passes)
        rows.append(row);ranges.append(rng);worst=max(worst,err)
        if index%16==15 or index==max(indices):print(index+1,'worst ratio',worst*2**24,'seconds',time.monotonic()-t0,flush=True)
    return {'config':asdict(cfg),'rows':rows,'ranges':ranges,'worst_ratio':worst*2**24,'source':'Midpoint linear seed Newton update through cubic order, with exact integer row tuning'}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--config',default='6,7,12,20,29,3');ap.add_argument('--out',default='radical_newton/cubic_tables.json');ap.add_argument('--search',type=int,default=2);ap.add_argument('--passes',type=int,default=2);ap.add_argument('--count',type=int)
    a=ap.parse_args();cfg=Config(*map(int,a.config.split(',')));out=build(cfg,a.search,a.passes,a.count);Path(a.out).write_text(json.dumps(out,indent=2));print('RESULT',out['config'],out['worst_ratio'],flush=True)
