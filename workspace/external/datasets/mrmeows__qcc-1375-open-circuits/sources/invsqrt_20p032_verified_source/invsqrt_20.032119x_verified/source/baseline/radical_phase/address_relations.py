"""Find exact low-AND inverse address formulas at the Horner boundary."""
from pathlib import Path
import json,itertools,time
import numpy as np
from address_probe import N
HERE=Path(__file__).resolve().parent
z=np.load(HERE/'address_state.npz');bits=z['bits'];mask=(1<<N)-1
samples=np.unique(np.r_[np.arange(0,2048),np.random.default_rng(159).integers(0,N,8192)])
q=[int.from_bytes(np.packbits(b,bitorder='little').tobytes(),'little') for b in bits]
sq=[int.from_bytes(np.packbits(b[samples],bitorder='little').tobytes(),'little') for b in bits]
smask=(1<<len(samples))-1;active=[i for i in range(len(q)) if q[i]]

def make_basis(exclude=()):
    basis={}
    for a,f in [(78,smask)]+[(a,sq[a]) for a in active if a not in exclude]:
        combo=1<<a
        while f:
            k=f.bit_length()-1
            if k in basis:v,c=basis[k];f^=v;combo^=c
            else:basis[k]=(f,combo);break
    return basis

def reduce(f,basis):
    combo=0
    for k,(v,c) in sorted(basis.items(),reverse=True):
        if f>>k&1:f^=v;combo^=c
    return f,combo

def val(combo):
    v=mask if combo>>78&1 else 0
    for a in active:
        if combo>>a&1:v^=q[a]
    return v

def terms(combo):return [a for a in range(79) if combo>>a&1]

def run(excluded_targets=()):
    basis=make_basis();products={};found=[];best={}
    print('basis',len(basis),'active',len(active),'samples',len(samples),flush=True)
    for a,b in itertools.combinations(active,2):
        products[a,b]=reduce(sq[a]&sq[b],basis)
    def product(a,b):
        if a==b:return 0,1<<a
        return products[min(a,b),max(a,b)]
    for a,b in itertools.combinations(active,2):
        seen={}
        for c in active:
            r1,c1=product(a,c);r2,c2=product(b,c);r,co=r1^r2,c1^c2
            candidates=[]
            if r==0:candidates.append((None,co))
            if r in seen:
                for d,dc in seen[r]:candidates.append((d,co^dc))
            seen.setdefault(r,[]).append((c,co))
            for d,combo in candidates:
                controls={a,b,c}|({d} if d is not None else set())
                ts=[t for t in range(14,22) if t not in controls and combo>>t&1]
                if not ts:continue
                # Pure parity factors simplify before certification/scheduling.
                left={a,b};right={c}|({d} if d is not None else set())
                score=len(left)+len(right)+combo.bit_count()
                if all(best.get(t,999)<=score for t in ts):continue
                value=(q[a]^q[b])&(q[c]^(q[d] if d is not None else 0))
                if val(combo)!=value:continue
                item={'left':sorted(left),'right':sorted(right),'linear':terms(combo),
                      'targets':ts,'toffolis':1,'verified_inputs':N,'xor_size':score}
                found.append(item)
                for t in ts:best[t]=min(best.get(t,999),score)
                print(item,flush=True)
    # A physical product is the sparse left-one-factor special case.
    for (a,b),(rem,combo) in products.items():
        if rem:continue
        ts=[t for t in range(14,22) if t not in (a,b) and combo>>t&1]
        if ts and val(combo)==q[a]&q[b]:
            item={'left':[a],'right':[b],'linear':terms(combo),'targets':ts,'toffolis':1,'verified_inputs':N}
            found.append(item);print(item,flush=True)
    (HERE/'address_relations.json').write_text(json.dumps(found,indent=2))
    print('one-AND targets',sorted(best),flush=True)
    return found

if __name__=='__main__':run()
