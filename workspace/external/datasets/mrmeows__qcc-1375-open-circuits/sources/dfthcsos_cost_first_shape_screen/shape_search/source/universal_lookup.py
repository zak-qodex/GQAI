"""Exact table-independent paired-product lookup, with optional streamed low cache.
All physical word bits are arbitrary inputs. The signed-projective gauge is an
explicit precondition; no precision is dropped. Runtime CCX count is at most the
closed-form bound in cost_scan.py. Nothing in official/ is changed.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(((ROOT/'compiler') if (ROOT/'compiler/source').is_dir() else ROOT.parent)/'source'),str(((ROOT/'compiler') if (ROOT/'compiler/official').is_dir() else ROOT.parent)/'official/kickmix')]
import numpy as np
import kickmix as km
from rank_parity import set_bits, coefficients, require_redundant_sign_bit, mobius_axis

def build_anf(delta,brot):
    delta=require_redundant_sign_bit(delta,brot);D,J=delta.shape;n=(D-1).bit_length()
    truth=np.stack([(delta[:,j]>>b)&1 for j in range(J) for b in range(brot-1)],axis=1).astype(np.uint8)
    ac=mobius_axis(truth,0)
    builder=km.CircuitBuilder();qs=list(builder.create_quantum_register(n,'selection'))
    for j in range(J):qs+=list(builder.create_quantum_register(brot,f'word_{j}'))
    scratch=list(builder.alloc_qubits(max(0,n-1)))
    groups=[[qs[n+j*brot+b]]+([qs[n+j*brot+brot-1]] if b==brot-2 else [])
            for j in range(J) for b in range(brot-1)]
    def apply(mask,control=None):
        for i in np.flatnonzero(ac[mask]):
            for target in groups[int(i)]:
                if control is None:builder.x(target)
                else:builder.cx(control,target)
    apply(0);cnt=0
    def walk(mask,control,last,degree):
        nonlocal cnt
        for bit in range(last+1,n):
            child=mask|(1<<bit)
            if child>=D:continue
            out=scratch[degree-1];builder.ccx(control,qs[bit],out);cnt+=1
            apply(child,out);walk(child,out,bit,degree+1);builder.del_and(control,qs[bit],out)
    for bit in range(n):
        apply(1<<bit,qs[bit]);walk(1<<bit,qs[bit],bit,1)
    c=builder.finish_circuit()
    assert int(c.operation_statistics().num_toffoli_like)==cnt==D-1-n
    return c,dict(T=cnt,Q=int(c.num_qubits))

def build(delta, brot, lowbits=4):
    if lowbits is None:return build_anf(delta,brot)
    delta=require_redundant_sign_bit(delta,brot)
    D,J=delta.shape; ac=coefficients(delta,brot,lowbits)
    A,L,O=ac.shape; H=A-1; n=(D-1).bit_length()
    builder=km.CircuitBuilder()
    qs=list(builder.create_quantum_register(n,'selection'))
    for j in range(J):qs+=list(builder.create_quantum_register(brot,f'word_{j}'))
    cnt=0
    def gate(name,*ids):
        nonlocal cnt
        getattr(builder,name.lower())(*[qs[i] for i in ids]);cnt+=(name=='CCX')
    high={0:None};hc=[]
    for mask in range(1,A):
        bit=mask.bit_length()-1
        if mask.bit_count()==1:high[mask]=lowbits+bit
        else:
            parent=mask^(1<<bit); q=len(qs);qs.extend(builder.alloc_qubits(1))
            high[mask]=q;t=(high[parent],lowbits+bit,q);gate('CCX',*t);hc.append(t)
    low={1<<bit:bit for bit in range(lowbits)};lc={}
    def create(mask,slot=None,parent=None):
        if parent is None:bit=mask.bit_length()-1;parent=mask^(1<<bit)
        else:bit=(mask^parent).bit_length()-1
        if slot is None:slot=len(qs);qs.extend(builder.alloc_qubits(1))
        t=(low[parent],bit,slot);gate('CCX',*t);low[mask]=slot;lc[mask]=t
    def erase(mask):
        a,b,q=lc.pop(mask);builder.del_and(qs[a],qs[b],qs[q]);del low[mask];return q
    streaming=lowbits==4
    if streaming:
        for mask in [3,5,6,7,9,10,11]:create(mask,parent=6 if mask==7 else None)
        stages=[list(range(1,12)),list(range(12,16))]
    else:
        for mask in range(1,L):
            if mask.bit_count()>1:create(mask)
        stages=[list(range(1,L))]
    if len(qs)>128:raise ValueError(f'ANGLE width {len(qs)} exceeds cap')
    groups=[[n+j*brot+b]+([n+j*brot+brot-1] if b==brot-2 else [])
            for j in range(J) for b in range(brot-1)]
    def targets(d):return [q for b in set_bits(d) for q in groups[b]]
    def linear(q,d):
        for t in targets(d):gate('CX',q,t)
    def product(left,right,d,basis):
        if not left or not right or not d:return
        if left==right:
            for i in set_bits(left):linear(basis[i],d)
            return
        p=(left&-left).bit_length()-1
        first=list(set_bits(left^(1<<p)))
        for i in first:gate('CX',basis[i],basis[p])
        if (right>>p)&1:right^=left^(1<<p)
        options=right&~(1<<p)
        if not options:raise AssertionError('dependent controls')
        q=(options&-options).bit_length()-1
        second=list(set_bits(right^(1<<q)))
        for i in second:gate('CX',basis[i],basis[q])
        pivot,*others=targets(d)
        for out in others:gate('CX',pivot,out)
        gate('CCX',basis[p],basis[q],pivot)
        for out in others:gate('CX',pivot,out)
        for i in reversed(second):gate('CX',basis[i],basis[q])
        for i in reversed(first):gate('CX',basis[i],basis[p])
    hi=[sum(int(ac[h,0,j])<<j for j in range(O)) for h in range(A)]
    lo=[sum(int(ac[0,l,j])<<j for j in range(O)) for l in range(L)];lo[0]=0
    terms=[]
    for inds in stages:
        stage=[]
        for o in range(O):
            pairs=[(sum(int(ac[h,l,o])<<(h-1) for h in range(1,A)),1<<i) for i,l in enumerate(inds)]
            stage.append((1<<o,pairs))
            for i in range(0,len(pairs)-1,2):
                (h1,l1),(h2,l2)=pairs[i:i+2]
                for a in set_bits(h1):
                    for b in set_bits(h2):
                        ix=(a+1)|(b+1)
                        if ix<A:hi[ix]^=1<<o
                lo[inds[i]|inds[i+1]]^=1<<o
        terms.append(stage)
    for si,(inds,stage) in enumerate(zip(stages,terms)):
        basis=[high[h] for h in range(1,A)]+[low[l] for l in inds]
        for d,pairs in stage:
            for i in range(0,len(pairs),2):
                h1,l1=pairs[i]
                if i+1==len(pairs):product(h1,l1<<H,d,basis)
                else:
                    h2,l2=pairs[i+1];product(h1^(l2<<H),h2^(l1<<H),d,basis)
        for l in inds:linear(low[l],lo[l])
        if streaming and si==0:
            freed=[erase(mask) for mask in [11,10,9,3]]
            for mask,q in zip([12,13,14,15],freed):create(mask,q)
    for q in targets(hi[0]):gate('X',q)
    for h in range(1,A):linear(high[h],hi[h])
    if streaming:
        for mask in [15,14,13,12,7,6,5]:erase(mask)
    else:
        for mask in reversed(range(1,L)):
            if mask in lc:erase(mask)
    for a,b,q in reversed(hc):builder.del_and(qs[a],qs[b],qs[q])
    c=builder.finish_circuit();assert cnt==int(c.operation_statistics().num_toffoli_like)
    return c,dict(T=cnt,Q=int(c.num_qubits))

if __name__=='__main__':
    import json
    from audit_general import audit
    from native_checks import check
    from cost_scan import cost
    records=[]
    for r,b,c,br in [(15,64,32,7),(15,64,32,8),(19,16,16,7),(20,16,16,7),(13,24,24,7),(10,129,60,8)]:
        budget=cost(r,b,c,br);D=76+r*b
        rng=np.random.default_rng(2301+r+b+br)
        delta=rng.integers(0,1<<(br-1),(D,4),dtype=np.int64)
        delta|=((delta>>(br-2))&1)<<(br-1)
        circuit,stats=build(delta,br,budget['lowbits'])
        path=ROOT/f'run/fixture_{r}_{b}_{c}_{br}.kmb';circuit.to_file(path,format='kmb')
        proof=audit(str(circuit),delta,circuit.num_qubits,brot=br)
        measured=check(circuit,delta,brot=br,repeats=8,seed=137)
        assert stats['T']==measured<=budget['angle_T_per_call_bound'] and stats['Q']==budget['angle_width']
        records.append(dict(shape=[r,b,c],brot=br,stats=stats,per_call_bound=budget['angle_T_per_call_bound'],proof=proof,native_T=measured,chemistry_PASS=False))
        print(json.dumps(records[-1]),flush=True)
    (ROOT/'results/lookup_fixture_checks.json').write_text(json.dumps(records,indent=2)+'\n')
