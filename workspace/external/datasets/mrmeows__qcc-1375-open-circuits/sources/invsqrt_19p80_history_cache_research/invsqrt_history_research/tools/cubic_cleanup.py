#!/usr/bin/env python3
"""Compile closed cleanup blocks as low-cost cubic diagonal phases.
Sampling is used only to propose an identity. Every accepted identity is
checked over every legal x and independently for every measurement symbol.
"""
from pathlib import Path
import sys,os,re,json,time,hashlib,itertools,collections
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'baseline/source/baseline'
sys.path[:0]=[str(BASE/'round6_root'),str(BASE/'official/kickmix')]
import phase_cone as P


def fit(state,target,preferred,max_cubics):
    indices=np.unique(np.r_[np.arange(1024),np.random.default_rng(78532).integers(0,P.N,6144)])
    wires=[i for i,v in enumerate(state) if v not in (0,P.MASK)]
    def sig(v):
        a=np.frombuffer(v.to_bytes((P.N+7)//8,'little'),np.uint8)
        return int.from_bytes(np.packbits((a[indices//8]>>(indices%8))&1,bitorder='little').tobytes(),'little')
    sv={i:sig(state[i]) for i in wires}
    terms=[()]+[(i,)for i in wires]+list(itertools.combinations(wires,2))
    basis={}
    def reduce(v):
        enc=0;rem=0
        while v:
            p=v.bit_length()-1
            if p in basis:
                a,b=basis[p];v^=a;enc^=b
            else:
                bit=1<<p;rem|=bit;v^=bit
        return rem,enc
    for k,t in enumerate(terms):
        v=(1<<len(indices))-1
        for i in t:v&=sv[i]
        # Standard echelon insertion stops on the first missing pivot.
        enc=1<<k
        while v:
            p=v.bit_length()-1
            if p in basis:
                a,b=basis[p];v^=a;enc^=b
            else:basis[p]=(v,enc);break
    tr,te=reduce(sig(target))
    def certify(cubics,enc):
        selected=[terms[k]for k in range(len(terms))if enc>>k&1]+list(cubics)
        y=0
        for t in selected:
            v=P.MASK
            for i in t:v&=state[i]
            y^=v
        return selected if y==target else None
    if not tr:return certify([],te)
    preferred=[q for q in preferred if q in sv]
    # Related ports first, then all remaining live registers. A one-cubic search
    # is exhaustive over these actual wire triples, not arbitrary linear forms.
    w=list(dict.fromkeys(preferred+wires))
    seen={};best=None
    for t in itertools.combinations(w,3):
        v=sv[t[0]]&sv[t[1]]&sv[t[2]]
        rr,enc=reduce(v)
        if not rr:continue
        if rr==tr:
            ans=certify([t],te^enc)
            if ans is not None:return ans
        if max_cubics>=2 and (tr^rr)in seen:
            other,oe=seen[tr^rr]
            ans=certify([t,other],te^enc^oe)
            if ans is not None:best=ans
        seen.setdefault(rr,(t,enc))
    return best


def main():
    src=ROOT/'historical_input_19p507.kmx';ls=src.read_text().splitlines()
    n=1+max(P.qs(src.read_text()));xs=np.arange(1,P.N+1,dtype=np.uint32)
    state=[int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')for i in range(22)]+[0]*(n-22)
    initial=state.copy();bounds={};stack=[]
    for i,l in enumerate(ls):
        if l.startswith('PUSH_CONDITION'):stack.append(i)
        elif l.startswith('POP_CONDITION'):
            s=stack.pop()
            if not any(z.startswith('PUSH_CONDITION')for z in ls[s+1:i]):bounds[s]=i
    changes={};records=[];start=time.monotonic();stack=[]
    for i,l in enumerate(ls):
        if i in bounds:
            e=bounds[i];cost=sum(z.split()[0]in ['CCX','CCZ','CSWAP']for z in ls[i+1:e])
            if cost>=2:
                f,proof=P.phase_of_block(ls,i,e,state)
                rec=dict(first=i,stop=e,old_toffolis=cost)
                if f is not None and set(f)=={None}:
                    preferred=list(dict.fromkeys(P.qs('\n'.join(ls[i+1:e]))))
                    ts=time.monotonic();ans=fit(state,f[None],preferred,min(cost-1,2))
                    rec.update(seconds=time.monotonic()-ts,accepted=ans is not None)
                    if ans is not None:
                        gates=proof['classical_replay'].copy()
                        gates += [('NEG'if not t else {1:'Z',2:'CZ',3:'CCZ'}[len(t)]+' '+' '.join('q'+str(q)for q in t))for t in ans]
                        newcost=sum(len(t)==3 for t in ans)
                        assert newcost<cost
                        rec.update(new_toffolis=newcost,terms=ans,proof=proof)
                        changes[i]=(e+1,[l]+gates+[ls[e]])
                else:rec.update(accepted=False,reason=proof.get('reason','multiple phase symbols'))
                records.append(rec);print(json.dumps({k:v for k,v in rec.items()if k not in ('terms','proof')}),flush=True)
        op=l.split()[0]
        if op=='PUSH_CONDITION':stack.append(state.copy())
        elif op=='POP_CONDITION':assert stack.pop()==state
        else:P.basis_step(state,l)
    assert not stack and state==initial
    out=[];i=0
    while i<len(ls):
        if i in changes:i,g=changes[i];out+=g
        else:out.append(ls[i]);i+=1
    text='\n'.join(out)+'\n';p=ROOT/'new/cubic_candidate';p.with_suffix('.kmx').write_text(text)
    c=P.km.Circuit(text);c.to_file(p.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    report=dict(status='EXHAUSTIVE_DOMAIN_PHASE_REWRITE',source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),num_qubits=c.num_qubits,static_toffolis=s.num_toffoli_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest(),changes=len(changes),records=records,seconds=time.monotonic()-start)
    p.with_suffix('.json').write_text(json.dumps(report,indent=2));print('DONE',json.dumps({k:v for k,v in report.items()if k!='records'}),flush=True)
if __name__=='__main__':main()
