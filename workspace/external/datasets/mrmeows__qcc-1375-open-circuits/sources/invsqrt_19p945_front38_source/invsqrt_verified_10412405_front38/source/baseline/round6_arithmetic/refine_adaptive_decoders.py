#!/usr/bin/env python3
"""Bounded exact nullspace rank search for frozen adaptive Boolean decoders."""
from pathlib import Path
import argparse,itertools,json,random,subprocess,tempfile,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round6_arithmetic'))
import adaptive_omitted as O
Q=O.Q;J=O.J;FULL=O.FULL

def refine(values,cert,seconds):
    variables=cert['variables'];n=len(variables);assert n<=64
    lin={};Q.add(lin,FULL,1<<n)
    for i,q in enumerate(variables):Q.add(lin,values[q],1<<i)
    assert len(lin)==n+1
    pairs=list(itertools.combinations(range(n),2));qb={};kernels=[]
    for k,(i,j)in enumerate(pairs):
        v,_=Q.reduce(lin,values[variables[i]]&values[variables[j]])
        v,comb=Q.add(qb,v,1<<k)
        if not v:kernels.append(Q.matrix(comb,pairs,n))
    def parity(names):
        v=0
        for q in names:v^=FULL if q==-1 else values[q]
        return v
    mats=[]
    for target in cert['targets']:
        mat=[0]*n
        for p in cert['joint_products']:
            if target not in p['targets']:continue
            rem,u=Q.reduce(lin,parity(p['left']));assert not rem
            rem,v=Q.reduce(lin,parity(p['right']));assert not rem
            mat=[a^b for a,b in zip(mat,J.wedge(u&((1<<n)-1),v&((1<<n)-1),n))]
        mats.append(mat)
    initial=[Q.rank(m)//2 for m in mats]
    with tempfile.TemporaryDirectory(prefix='invsqrt_round6_minrank_')as td:
        problem=Path(td)/'problem.txt';result=Path(td)/'result.txt'
        problem.write_text(f'{n} {len(kernels)} {len(mats)}\n'+'\n'.join(' '.join(map(str,m))for m in kernels+mats)+'\n')
        subprocess.run([str(ROOT/'round4_root/minrank'),str(problem),str(result),str(seconds),'626091'],check=True)
        raw=result.read_text().splitlines();nn,nt,attempts=map(int,raw[0].split());assert(nn,nt)==(n,len(mats))
        mats=[]
        for line in raw[1:]:
            rank,*mat=map(int,line.split());assert len(mat)==n and Q.rank(mat)==rank;mats.append(mat)
    best=None
    for trial in range(3):
        products=J.shared_factor(mats,n,random.Random(62810+trial),wide=False)
        if best is None or len(products)<len(best):best=products
    names=lambda mask:[q for j,q in enumerate(variables)if mask>>j&1]
    joint=[dict(left=names(u),right=names(v),targets=[cert['targets'][t]for t in ts])for u,v,ts in best]
    affine=[]
    for t in cert['targets']:
        residual=values[t]
        for p in joint:
            if t in p['targets']:residual^=parity(p['left'])&parity(p['right'])
        rem,co=Q.reduce(lin,residual);assert not rem
        affine.append(dict(target=t,linear=names(co),constant=bool(co>>n&1)))
    new=dict(cert,joint_products=joint,affine=affine,toffolis=len(joint),
        independent_toffolis=sum(Q.rank(m)//2 for m in mats),rank_refinement=dict(seconds=seconds,attempts=attempts,
          initial_products=initial,final_products=[Q.rank(m)//2 for m in mats],quadratic_rank=len(qb),quadratic_nullity=len(kernels)))
    print('REFINED',cert['name'],cert['toffolis'],'->',new['toffolis'],new['rank_refinement'],flush=True)
    return new if new['toffolis']<cert['toffolis']else cert

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('table',type=Path);p.add_argument('certificates',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--group',type=int,default=5);p.add_argument('--seconds',type=float,default=8)
    a=p.parse_args();data=json.loads(a.table.read_text());lay=O.G.layout(data,a.group,True)
    values=O.table_values(O.G.expand(data),lay);certs=json.loads(a.certificates.read_text());new={}
    for name,cert in certs.items():
        new[name]=refine(values,cert,a.seconds)
        a.output.write_text(json.dumps(new,indent=2)+'\n')
    print('TOTAL',sum(c['toffolis']for c in certs.values()),'->',sum(c['toffolis']for c in new.values()),flush=True)

if __name__=='__main__':main()
