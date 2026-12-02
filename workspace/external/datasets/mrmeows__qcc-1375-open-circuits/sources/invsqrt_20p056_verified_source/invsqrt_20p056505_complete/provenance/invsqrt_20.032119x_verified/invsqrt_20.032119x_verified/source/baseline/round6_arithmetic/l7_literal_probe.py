#!/usr/bin/env python3
"""Exhaust the small quadratic cosets for literal seventh-L omissions."""
from pathlib import Path
import hashlib,itertools,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'round5_phase')]
import l6_exact as L
A=L.A;F=L.MASK

def solve(values,target,omitted):
    names=[];basis={};A.add(basis,F,1<<127)
    for q,x in sorted(values.items()):
        if q in omitted:continue
        rem,_=A.add(basis,x,1<<len(names))
        if rem:names.append(q)
    n=len(names);pairs=list(itertools.combinations(range(n),2));qb={};kernels=[]
    for k,(i,j)in enumerate(pairs):
        v,_=A.reduce(basis,values[names[i]]&values[names[j]])
        v,comb=A.add(qb,v,1<<k)
        if not v:kernels.append(comb)
    rem,_=A.reduce(basis,values[target]);rem,pm=A.reduce(qb,rem)
    info=dict(target=target,variables=names,affine_dimension=len(basis),quadratic_dimension=len(qb),
              quadratic_kernel_dimension=len(kernels),in_quadratic_span=not bool(rem))
    if rem:return info
    assert len(kernels)<=12
    candidates=[]
    for mask in range(1<<len(kernels)):
        candidate=pm
        for i,k in enumerate(kernels):
            if mask>>i&1:candidate^=k
        candidates.append((A.rank(A.matrix(candidate,pairs,n)),candidate))
    rank,pm=min(candidates)
    products,_=A.factor(pm,pairs,n)
    wires=lambda v:[q for i,q in enumerate(names)if v>>i&1]
    products=[[wires(u),wires(v)]for u,v in products]
    residual=values[target]
    for u,v in products:residual^=L.parity(u,values,F)&L.parity(v,values,F)
    rem,lin=A.reduce(basis,residual);assert not rem
    relation=dict(target=target,products=products,linear=([-1]if lin>>127&1 else[])+wires(lin),
                  toffolis=len(products),variables=names)
    assert L.relation_value(relation,values,F)==values[target]
    return dict(info,relation=relation,minimum_quadratic_products=rank//2,exhausted_coset_size=len(candidates))

def main():
    probe=json.loads((ROOT/'round5_arithmetic/late_lword_probe.json').read_text())
    checkpoint=next(c for c in probe['checkpoints']if c['checkpoint']==11917)
    values={int(q):int(v,16)for q,v in checkpoint['tables'].items()}
    omitted=set(L.TARGETS)
    retained=[61,46,62,57,22,23,47,48,24,25,66,49,63,50]
    results=[solve(values,t,omitted|{t})for t in retained]
    output=ROOT/'round6_arithmetic/l7_literal_probe.json'
    output.write_text(json.dumps(dict(post_inner_checkpoint=11917,old_omitted=sorted(omitted),results=results),indent=2)+'\n')
    for r in results:print(r['target'],r.get('minimum_quadratic_products','NO_QUADRATIC'),flush=True)

if __name__=='__main__':main()
