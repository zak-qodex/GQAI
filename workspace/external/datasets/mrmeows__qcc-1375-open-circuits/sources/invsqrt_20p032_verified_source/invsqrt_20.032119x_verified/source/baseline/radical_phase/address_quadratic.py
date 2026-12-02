"""Low-rank quadratic inverse address encodings in the saved constant word.

Every identity is checked over all 3,133,452 legal x.  Reconstructing a
quadratic of alternating-matrix rank 2r uses r Toffolis, with CNOT parity
changes on existing wires and no clean scratch allocation.
"""
from pathlib import Path
import argparse,json,itertools,random,time
import numpy as np
from address_probe import N,LW

HERE=Path(__file__).resolve().parent

def add(basis,v,c):
    while v:
        k=v.bit_length()-1
        if k not in basis:basis[k]=(v,c);return v,c
        w,d=basis[k];v^=w;c^=d
    return v,c

def reduce(basis,v):
    c=0
    for k,(w,d) in sorted(basis.items(),reverse=True):
        if v>>k&1:v^=w;c^=d
    return v,c

def rank(rows):
    b={}
    for v in rows:add(b,v,0)
    return len(b)

def matrix(pm,pairs,n):
    rows=[0]*n
    while pm:
        bit=pm&-pm;k=bit.bit_length()-1;i,j=pairs[k]
        rows[i]^=1<<j;rows[j]^=1<<i;pm^=bit
    return rows

def factor(pm,pairs,n):
    """Return parity products, plus Boolean-linear diagonal correction."""
    rows=matrix(pm,pairs,n);products=[];lin=0
    while any(rows):
        i=next(i for i,r in enumerate(rows) if r)
        j=(rows[i]&-rows[i]).bit_length()-1
        # u=row_j and v=row_i contain complementary pivot variables.
        u,v=rows[j],rows[i]
        products.append((u,v));lin^=u&v
        for a in range(n):
            if u>>a&1:rows[a]^=v
            if v>>a&1:rows[a]^=u
        assert rows[i]==0 and rows[j]==0
    return products,lin

def solve(park,attempts=10000,seed=6041):
    cache=np.load(HERE/'address_state.npz');bits=cache['bits'];addr=cache['addr']
    _,indices=np.unique(addr,return_index=True)
    assert len(indices)==256
    variables=sorted(set(LW)| (set(range(14,22))-set(park)))
    n=len(variables);full=(1<<256)-1
    table={q:sum(int(b)<<i for i,b in enumerate(bits[q,indices])) for q in variables+list(park)}
    linbasis={}
    add(linbasis,full,1<<n)
    for i,q in enumerate(variables):add(linbasis,table[q],1<<i)
    assert len(linbasis)==n+1
    pairs=list(itertools.combinations(range(n),2));quadbasis={};kernels=[];product_linear=[]
    for k,(i,j) in enumerate(pairs):
        v,lc=reduce(linbasis,table[variables[i]]&table[variables[j]])
        product_linear.append(lc)
        v,co=add(quadbasis,v,1<<k)
        if not v:kernels.append(co)
    print('park',park,'variables',n,'quad rank',len(quadbasis),'kernel',len(kernels),flush=True)
    rng=random.Random(seed);results=[]
    # Cache quadratic rows for kernels to avoid expanding each random form.
    kernel_rows=[matrix(k,pairs,n) for k in kernels]
    for target in park:
        rem,lc=reduce(linbasis,table[target]);rem,pm=reduce(quadbasis,rem)
        if rem:print('NO_QUADRATIC',target,flush=True);return None
        best_pm=pm;best_rows=matrix(pm,pairs,n);best_rank=rank(best_rows)
        current_pm=pm;current_rows=best_rows[:]
        for trial in range(attempts):
            # Random walk within exact nullspace; retain every lower-rank hit.
            k=rng.randrange(len(kernels));current_pm^=kernels[k]
            current_rows=[a^b for a,b in zip(current_rows,kernel_rows[k])]
            rr=rank(current_rows)
            if rr<best_rank:
                best_rank=rr;best_pm=current_pm;best_rows=current_rows[:]
                print('target',target,'rank',rr,'trial',trial,flush=True)
            if trial%100==99:current_pm=best_pm;current_rows=best_rows[:]
        # Recover the exact affine part after selecting a quadratic solution.
        value=table[target]
        for k,(i,j) in enumerate(pairs):
            if best_pm>>k&1:value^=table[variables[i]]&table[variables[j]]
        rem,linear=reduce(linbasis,value);assert not rem
        products,diag=factor(best_pm,pairs,n);linear^=diag
        def value_parity(mask):
            v=0
            for i,q in enumerate(variables):
                if mask>>i&1:v^=table[q]
            return v
        check=full if linear>>n&1 else 0
        for i,q in enumerate(variables):
            if linear>>i&1:check^=table[q]
        for u,v in products:check^=value_parity(u)&value_parity(v)
        assert check==table[target]
        # Independent exhaustive legal-input certification.
        result=(np.ones(N,dtype=np.uint8) if linear>>n&1 else np.zeros(N,dtype=np.uint8))
        for i,q in enumerate(variables):
            if linear>>i&1:result^=bits[q]
        encoded=[]
        for u,v in products:
            left=[q for i,q in enumerate(variables) if u>>i&1]
            right=[q for i,q in enumerate(variables) if v>>i&1]
            result^=np.bitwise_xor.reduce(bits[left],axis=0)&np.bitwise_xor.reduce(bits[right],axis=0)
            encoded.append([left,right])
        assert np.array_equal(result,bits[target]),target
        item={'target':target,'products':encoded,'linear':[q for i,q in enumerate(variables) if linear>>i&1],
              'constant':bool(linear>>n&1),'toffolis':len(products),'rank':best_rank,'verified_inputs':N}
        results.append(item);print('RESULT',target,'Toffoli',len(products),flush=True)
    return {'park':list(park),'variables':variables,'relations':results,'toffolis':sum(x['toffolis'] for x in results),'verified_inputs':N}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--park',type=int,nargs='+',default=[18,19,20]);ap.add_argument('--attempts',type=int,default=20000)
    ap.add_argument('--output',type=Path,default=HERE/'address_quadratic3.json');a=ap.parse_args()
    out=solve(a.park,a.attempts)
    if out:a.output.write_text(json.dumps(out,indent=2))
