#!/usr/bin/env python3
"""Fixed-function rank refinement; exactly checks every one of 256 addresses."""
from pathlib import Path
import sys,json,gzip,itertools,subprocess,time,argparse
BASE=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/baseline')
sys.path[:0]=[str(BASE/'round6_memory'),str(BASE/'round7_memory')]
import pool_lookup as L
import refine_l7_lookup as R
A,D,F=L.A,L.D,L.F

def value(mask,values):
    v=0
    for i,a in enumerate(values):
        if mask>>i&1:v^=a
    return v

def wedge(u,v,n):
    return [((v if u>>i&1 else 0)^(u if v>>i&1 else 0)) for i in range(n)]

def refine(cert,index,seconds,seed,out):
    values,active,remaining,done=R.frontier(cert,index)
    old=cert['lookup']['decoders'][index]
    variables,base,pairs,quad,kernel=D.quadratic_problem(values);n=len(variables);pos={q:i for i,q in enumerate(variables)}
    vals=[values[q] for q in variables]
    initial=[0]*n
    for left,right in old['products']:
        u=sum(1<<pos[q]for q in left);v=sum(1<<pos[q]for q in right)
        initial=[x^y for x,y in zip(initial,wedge(u,v,n))]
    low=[]
    # Enumerate all degree-two identities with a fixed available left form.
    for i,a in enumerate(vals):
        sub={}
        for j,b in enumerate(vals):
            rem,_=A.reduce(base,a&b);rem,mask=A.add(sub,rem,1<<j)
            if not rem:
                w=wedge(1<<i,mask,n)
                if any(w):low.append(w)
    # Also expose identities whose left forms are the actual parents of
    # temporary ANDs, not just a single available wire.
    for feature in active:
        if not all(q==-1 or q in pos for q in feature['left']+feature['right']):continue
        u=sum(1<<pos[q]for q in feature['left']if q!=-1)
        v=sum(1<<pos[q]for q in feature['right']if q!=-1)
        w=1<<pos[feature['wire']]
        low.extend([wedge(u,v,n),wedge(u,w,n),wedge(v,w,n)])
    low=list({tuple(r):r for r in low if any(r)}.values())
    # Oversample the low-rank exact kernel directions in the proposal list.
    directions=low*12+kernel
    path=out.with_name(out.name+f'_stage{index:02}')
    inp=path.with_suffix('.input');res=path.with_suffix('.result')
    inp.write_text(f'{n} {len(directions)} 1\n'+'\n'.join(' '.join(map(str,row))for row in directions+[initial])+'\n')
    before=time.monotonic()
    subprocess.run([str(BASE/'round4_root/minrank'),str(inp),str(res),str(seconds),str(seed)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    lines=res.read_text().splitlines();rank,*mat=map(int,lines[1].split())
    pm=sum(((mat[i]>>j)&1)<<k for k,(i,j) in enumerate(pairs))
    products,_=A.factor(pm,pairs,n);pv=0
    for u,v in products:pv^=value(u,vals)&value(v,vals)
    goal=int(old['value'],16);rem,aff=A.reduce(base,goal^pv);assert not rem
    names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    result=dict(old,products=[[names(u),names(v)]for u,v in products],linear=names(aff),constant=bool(aff>>n&1),rank=rank,toffolis=len(products),variables=variables)
    record=dict(index=index,old=old['toffolis'],new=len(products),low_rank_kernel_directions=len(low),all_kernel_directions=len(kernel),seconds=time.monotonic()-before,exact_256_addresses=True,certificate=result)
    path.with_suffix('.json').write_text(json.dumps(record,indent=2)+'\n')
    print('REFINED',index,old['toffolis'],'->',len(products),'kernel',len(low),len(kernel),flush=True)
    return record

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--indices',default='20,23,24,25');ap.add_argument('--seconds',type=float,default=5);ap.add_argument('--seed',type=int,default=290731);ap.add_argument('--output',type=Path,default=Path('/mnt/data/invsqrt_resume/round8/lookup_fixed'));a=ap.parse_args()
    src=Path('/mnt/data/invsqrt_resume/research/workspace/round7_memory/l7_initial188_pool40.certificate.json.gz')
    cert=json.loads(gzip.decompress(src.read_bytes()))
    reports=[refine(cert,index,a.seconds,a.seed+index,a.output)for index in map(int,a.indices.split(','))]
    a.output.with_suffix('.summary.json').write_text(json.dumps(reports,indent=2)+'\n')
