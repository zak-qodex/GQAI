"""Low-Toffoli exact parity-product reconstruction of delayed coefficient bits.
Fix a few random affine factors; solve their partner factors and the remaining
affine term over GF(2), with all256 lookup addresses as exact constraints.
"""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,'qubit')
import curvature_arbitrary_product as C
T=json.loads(Path('qubit/tables.json').read_text());ALL={int(q):sum(int(v)<<i for i,v in enumerate(t['values'])) for q,t in T.items()}
for a in range(8):ALL[14+a]=sum(1<<i for i in range(256) if i>>a&1)
mask=(1<<256)-1

def search(targets,omit=(39,40,76,48),products=5,tries=1000,seed=7251):
    inputs=[];base={}
    for q in [-1]+[q for q in ALL if q not in set(targets)|set(omit)]:
        v=mask if q==-1 else ALL[q]
        if C.add(base,v,1<<len(inputs)):inputs.append((q,v))
    n=len(inputs);remtargets={t:C.reduce(ALL[t],base)[0] for t in targets}
    prod=[[C.reduce(u&v,base)[0] for q,v in inputs] for qq,u in inputs]
    rng=random.Random(seed);t0=time.time();best=0
    for attempt in range(tries):
        left=[rng.getrandbits(n-1)<<1 for _ in range(products)];basis={}
        for k,u in enumerate(left):
            tmp=[0]*n
            for i in range(1,n):
                if u>>i&1:
                    for j in range(n):tmp[j]^=prod[i][j]
            for j,v in enumerate(tmp):C.add(basis,v,1<<(k*n+j))
        if len(basis)>best:best=len(basis);print('attempt',attempt,'rank',best,'codim',256-n,'n',n,'seconds',time.time()-t0,flush=True)
        solved={t:C.reduce(v,basis) for t,v in remtargets.items()}
        if any(v for v,_ in solved.values()):continue
        results=[]
        for t in targets:
            residual=ALL[t];out=[]
            for k,u in enumerate(left):
                vmask=(solved[t][1]>>(k*n))&((1<<n)-1)
                uv=0;vv=0
                for j,(q,val) in enumerate(inputs):
                    if u>>j&1:uv^=val
                    if vmask>>j&1:vv^=val
                residual^=uv&vv
                if vmask:out.append([[q for j,(q,val) in enumerate(inputs) if u>>j&1],[q for j,(q,val) in enumerate(inputs) if vmask>>j&1]])
            bad,w=C.reduce(residual,base);assert not bad
            linear=[q for j,(q,val) in enumerate(inputs) if w>>j&1]
            check=0
            for q in linear:check^=mask if q==-1 else ALL[q]
            for a,b in out:
                va=0;vb=0
                for q in a:va^=mask if q==-1 else ALL[q]
                for q in b:vb^=mask if q==-1 else ALL[q]
                check^=va&vb
            assert check==ALL[t]
            results.append({'target':t,'products':out,'linear':linear,'toffolis':len(out)})
        return {'targets':list(targets),'omit':list(omit),'products':products,'attempt':attempt,'basis':n,'rank':len(basis),'relations':results,'verified_addresses':256,'seconds':time.time()-t0}
    return {'targets':list(targets),'found':False,'best_rank':best,'basis':n,'seconds':time.time()-t0}
if __name__=='__main__':
    res=search([38,67,37,58,57],products=5,tries=500)
    print(res,flush=True);Path('radical_newton/highword_parity_products.json').write_text(json.dumps(res,indent=2))
