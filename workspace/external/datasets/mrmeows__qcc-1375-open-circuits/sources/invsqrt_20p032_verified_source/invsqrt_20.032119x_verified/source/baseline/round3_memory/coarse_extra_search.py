"""Find single-product exact identities using all coarse curvature features."""
from pathlib import Path
import json,itertools,time
ROOT=Path(__file__).resolve().parents[1]
C=json.loads((ROOT/'gate/curvature_table.json').read_text())

def echelon(columns):
    basis={}
    for j,v in enumerate(columns):
        comb=1<<j
        while v:
            p=v.bit_length()-1
            if p in basis:v^=basis[p][0];comb^=basis[p][1]
            else:basis[p]=(v,comb);break
    return basis

def solve(v,basis):
    comb=0
    while v:
        p=v.bit_length()-1
        if p not in basis:return None
        v^=basis[p][0];comb^=basis[p][1]
    return comb

def remainder(v,basis):
    for p,(row,_) in sorted(basis.items(),reverse=True):
        if v>>p&1:v^=row
    return v

def bitfn(q):
    if 14<=q<=21:return sum(((x>>(q-14))&1)<<x for x in range(256))
    j=C['outputs'].index(q)
    return sum(((v>>j)&1)<<i for i,v in enumerate(C['table']))

def one_product(target,inputs):
    full=(1<<256)-1;values=[bitfn(q) for q in inputs]
    linear=echelon([full]+values);goal=bitfn(target);res=remainder(goal,linear)
    if not res:
        co=solve(goal,linear)
        return dict(target=target,products=[],linear=[q for j,q in enumerate([-1]+inputs) if co>>j&1])
    a=0;oldgray=0
    for k in range(1,1<<len(inputs)):
        gray=k^(k>>1);changed=(gray^oldgray).bit_length()-1;a^=values[changed];oldgray=gray
        products=[remainder(a&v,linear) for v in values];b=solve(res,echelon(products))
        if b is None:continue
        bv=0
        for j,v in enumerate(values):
            if b>>j&1:bv^=v
        lin=solve(goal^(a&bv),linear);assert lin is not None
        return dict(target=target,products=[[[q for j,q in enumerate(inputs) if gray>>j&1],
                                              [q for j,q in enumerate(inputs) if b>>j&1]]],
                    linear=[q for j,q in enumerate([-1]+inputs) if lin>>j&1])

def main():
    trials=[(68,[17,18,19,20,21,72,63,71,42,75,76]),
            (68,[16,17,18,19,20,21,72,63,71,42,75,76,57]),
            (57,[16,17,18,19,20,21,72,63,71,42,75,76]),
            (58,[14,15,16,17,18,19,20,21,72,63,71,42,75]),
            (59,[14,15,16,17,18,19,20,21,72,63,71,42,75,76,57,68])]
    results=[]
    for target,inputs in trials:
        start=time.time();relation=one_product(target,inputs)
        record=dict(target=target,inputs=inputs,relation=relation,seconds=time.time()-start)
        print(json.dumps(record),flush=True);results.append(record)
    (ROOT/'round3_memory/coarse_extra_search.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
