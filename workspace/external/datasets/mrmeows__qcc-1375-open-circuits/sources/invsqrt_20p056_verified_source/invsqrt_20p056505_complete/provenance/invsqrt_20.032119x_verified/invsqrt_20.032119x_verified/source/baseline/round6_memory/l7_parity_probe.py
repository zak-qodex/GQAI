#!/usr/bin/env python3
"""Exact two-coordinate missing-direction probe for late L-word recovery."""
from pathlib import Path
import hashlib,itertools,json,sys,time
import pool_lookup as L
A,F,ROOT=L.A,L.F,L.ROOT
OMITTED={26,27,51,52,28,58}
RETAINED=[61,46,62,57,22,23,47,48,24,25,66,49,63,50]

def probe(tables,a,b):
    values={q:v for q,v in tables.items()if q not in OMITTED and q!=a}
    values[b]=tables[a]^tables[b]
    variables=sorted(values);n=len(variables);base={};A.add(base,F,1<<n)
    for i,q in enumerate(variables):assert A.add(base,values[q],1<<i)[0]
    pairs=list(itertools.combinations(range(n),2));quad={};kernel=[]
    for k,(i,j)in enumerate(pairs):
        residual,_=A.reduce(base,values[variables[i]]&values[variables[j]])
        residual,comb=A.add(quad,residual,1<<k)
        if not residual:kernel.append(comb)
    residual,_=A.reduce(base,tables[a]);residual,pm=A.reduce(quad,residual)
    row=dict(omitted=a,encoded=b,encoding=f'q{b}=oldq{a} XOR oldq{b}',variables=variables,affine_rank=len(base),quadratic_rank=len(quad),kernel_dimension=len(kernel),representable=not residual)
    if residual:return row
    assert len(kernel)<=16,len(kernel)
    best=(A.rank(A.matrix(pm,pairs,n)),pm)
    current=pm;previous=0
    for index in range(1,1<<len(kernel)):
        gray=index^(index>>1);changed=gray^previous;current^=kernel[(changed&-changed).bit_length()-1];previous=gray
        rank=A.rank(A.matrix(current,pairs,n))
        if rank<best[0]:best=rank,current
    products,_=A.factor(best[1],pairs,n);delta=tables[a]
    vals=[values[q]for q in variables]
    for left,right in products:delta^=L.P.mask_value(left,vals)&L.P.mask_value(right,vals)
    residual,affine=A.reduce(base,delta);assert not residual
    names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    row.update(toffolis=len(products),rank=best[0],products=[[names(u),names(v)]for u,v in products],linear=names(affine),constant=bool(affine>>n&1),quadratic_rank_optimal=True)
    check=F if row['constant']else 0
    for q in row['linear']:check^=values[q]
    for left,right in row['products']:
        x=y=0
        for q in left:x^=values[q]
        for q in right:y^=values[q]
        check^=x&y
    assert check==tables[a]
    return row

def main():
    source=ROOT/'round5_arithmetic/late_lword_probe.json';data=json.loads(source.read_text());checkpoint=next(r for r in data['checkpoints']if r['checkpoint']==11917)
    tables={int(q):int(v,16)for q,v in checkpoint['tables'].items()};start=time.monotonic();rows=[]
    for a,b in itertools.combinations(RETAINED,2):
        row=probe(tables,a,b);rows.append(row)
        if row['representable']:print('PASS',a,b,'T',row['toffolis'],'kernel',row['kernel_dimension'],flush=True)
    result=dict(table_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),checkpoint=11917,original_retained=RETAINED,original_omitted=sorted(OMITTED),tested=len(rows),representable=sum(r['representable']for r in rows),seconds=time.monotonic()-start,results=rows)
    (ROOT/'round6_memory/l7_parity_probe.json').write_text(json.dumps(result,indent=2)+'\n')
    print('DONE',result['tested'],result['representable'],result['seconds'],flush=True)

if __name__=='__main__':main()
