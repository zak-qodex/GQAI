"""Exact few-product intersection of a decoder space and coefficient space."""
from pathlib import Path
import argparse,gzip,json,subprocess,sys
import parity_bootstrap_lookup as P
D,A,ROOT,F=P.D,P.A,P.ROOT,P.F

def find_products(values,targets,products,seconds,seed,work,full=F):
    variables=[];independent={};A.add(independent,full,0)
    for q,value in values.items():
        rem,_=A.add(independent,value,0)
        if rem:variables.append(q)
    n=len(variables);base={};A.add(base,full,1<<n)
    for i,q in enumerate(variables):A.add(base,values[q],1<<i)
    words=lambda v:' '.join(str(v>>(64*k)&((1<<64)-1))for k in range(4))
    inp=work.with_suffix('.products.input');res=work.with_suffix('.products.result')
    inp.write_text(f'{n} {len(targets)} {products}\n'+words(full)+'\n'+'\n'.join(words(values[q])for q in variables)+'\n'+'\n'.join(words(t['value'])for t in targets)+'\n')
    subprocess.run([str(ROOT/'round6_memory/subspace_products'),str(inp),str(res),str(seconds),str(seed)],check=True)
    lines=res.read_text().splitlines();status=lines[0].split();trials=int(status[1])
    if status[0]=='MISS':return None,dict(trials=trials,products=products,features=n)
    output_coeff=int(status[2]);lefts=list(map(int,lines[1].split()));vals=[values[q]for q in variables]
    product_basis=dict(base)
    for k,left in enumerate(lefts):
        lv=P.mask_value(left,vals)
        for j,q in enumerate(variables):A.add(product_basis,lv&values[q],1<<(n+1+k*n+j))
    goal=mask=0
    for i,t in enumerate(targets):
        if output_coeff>>i&1:goal^=t['value'];mask^=t['mask']
    rem,encoding=A.reduce(product_basis,goal);assert not rem
    rows=[0]*n
    for k,left in enumerate(lefts):
        right=encoding>>(n+1+k*n)&((1<<n)-1)
        for j in range(n):
            if left>>j&1:rows[j]^=right
            if right>>j&1:rows[j]^=left
    pairs=[(i,j)for i in range(n)for j in range(i+1,n)]
    pm=sum(((rows[i]>>j)&1)<<k for k,(i,j)in enumerate(pairs));factored,_=A.factor(pm,pairs,n)
    product_value=0
    for left,right in factored:product_value^=P.mask_value(left,vals)&P.mask_value(right,vals)
    rem,affine=A.reduce(base,goal^product_value);assert not rem
    names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    cert=dict(mask=mask,output_coeff=output_coeff,pivot=(output_coeff&-output_coeff).bit_length()-1,value=hex(goal),
              products=[[names(u),names(v)]for u,v in factored],linear=names(affine),constant=bool(affine>>n&1),
              toffolis=len(factored),rank=2*len(factored),attempts=trials,variables=variables,
              method='Exact fixed-left product-space/output-space intersection')
    actual=product_value^(full if cert['constant']else 0)
    for q in cert['linear']:actual^=values[q]
    assert actual==goal
    return cert,dict(trials=trials,products=products,features=n)

def decode(values,remaining,active,seconds,work,seed):
    for r,limit in ((4,seconds),(5,0.2),(6,0.2),(7,0.2),(8,0.2)):
        cert,meta=find_products(values,remaining,r,limit,seed+7919*r,work)
        if cert is not None:return cert
    raise RuntimeError('No bounded exact output intersection')

if __name__=='__main__':
    P.decode=decode
    if '--output'not in sys.argv:sys.argv+=['--output','round6_memory/subspace35']
    if '--seeds'not in sys.argv:sys.argv+=['--seeds','35']
    P.main()
