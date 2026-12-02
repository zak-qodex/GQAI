"""Replace a cubic phase by an exact quadratic phase on the legal domain.

The target CCZ is diagonal. If its Boolean phase equals an affine/quadratic
polynomial of already-live wires, that polynomial uses only free NEG/Z/CZ
gates under the same classical condition. Every accepted representation is
certified with complete-domain truth bitsets; a sample residual is already
a rigorous witness that no quadratic representation exists in that span.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['radical_norm','official/kickmix']]
import borrow_allocator as B
import kickmix as km
N=3133452

def solve_value(state,active,target,preferred,indices):
    mask=(1<<N)-1
    if not target:return [],dict(rank=0,witness_samples=0,full_domain_match=True,terms=0)
    if target==mask:return [()],dict(rank=1,witness_samples=0,full_domain_match=True,terms=1)
    wires=list(dict.fromkeys(preferred+sorted(q for q in active if state[q] and q not in preferred)))
    for attempt in range(12):
        sig=[];byte_idx=indices//8;bit_idx=indices%8
        for q in wires:
            ar=np.frombuffer(state[q].to_bytes((N+7)//8,'little'),dtype=np.uint8)
            sig.append(int.from_bytes(np.packbits((ar[byte_idx]>>bit_idx)&1,bitorder='little').tobytes(),'little'))
        fullsig=(1<<len(indices))-1;features=[()]+[(q,)for q in wires]
        vals=[fullsig]+sig
        for i,q in enumerate(wires):
            for j,p in enumerate(wires[:i]):features.append((p,q));vals.append(sig[j]&sig[i])
        basis={}
        for i,v in enumerate(vals):
            comb=1<<i
            while v:
                p=v.bit_length()-1
                if p in basis:v^=basis[p][0];comb^=basis[p][1]
                else:basis[p]=(v,comb);break
        ar=np.frombuffer(target.to_bytes((N+7)//8,'little'),dtype=np.uint8)
        v=int.from_bytes(np.packbits((ar[byte_idx]>>bit_idx)&1,bitorder='little').tobytes(),'little');comb=0
        while v:
            p=v.bit_length()-1
            if p not in basis:return None,dict(rank=len(basis),witness_samples=len(indices),span_negative=True)
            v^=basis[p][0];comb^=basis[p][1]
        terms=[f for i,f in enumerate(features)if comb>>i&1];actual=0
        for term in terms:
            value=mask
            for q in term:value&=state[q]
            actual^=value
        bad=actual^target
        if not bad:return terms,dict(rank=len(basis),witness_samples=len(indices),full_domain_match=True,terms=len(terms))
        witness=(bad&-bad).bit_length()-1
        indices=np.r_[indices,witness]
    return None,dict(rank=len(basis),witness_samples=len(indices),unresolved=True)

def solve_phase(state,active,controls,indices):
    target=state[controls[0]]&state[controls[1]]&state[controls[2]]
    return solve_value(state,active,target,controls,indices)

def transform(lines):
    maxq=max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines))));mask=(1<<N)-1
    xs=np.arange(1,N+1,dtype=np.uint32);q=[0]*(maxq+1)
    for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    initial=q.copy();active=set(range(22));stack=[];out=[];records=[];t0=time.time()
    sample=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261027).integers(0,N,size=4096)])
    for ix,line in enumerate(lines):
        op=line.split()[0];v=B.qs(line)
        if op not in ['REGISTER','APPEND_TO_REGISTER','INFO_TAG']:active.update(v)
        if op=='CCZ':
            terms,rec=solve_phase(q,active,v,sample)
            rec.update(line=ix,old=line,changed=terms is not None)
            if terms is not None:
                suffix=(' if '+line.split(' if ')[1]) if ' if 'in line else ''
                gates=[('NEG' if not term else 'Z '+f'q{term[0]}' if len(term)==1 else f'CZ q{term[0]} q{term[1]}')+suffix for term in terms]
                out+=gates;rec['new']=gates
            else:out.append(line)
            records.append(rec);print('PHASE',ix,rec['changed'],'rank',rec['rank'],'terms',rec.get('terms'), 'seconds',round(time.time()-t0,2),flush=True)
            continue
        out.append(line)
        if op=='PUSH_CONDITION':stack.append(q.copy())
        elif op=='POP_CONDITION':assert stack.pop()==q,ix
        elif op in ['R','HMR']:
            if op=='R':assert not q[v[0]],(ix,line)
            q[v[0]]=0
            if op=='HMR':active.remove(v[0])
        elif op=='X':q[v[0]]^=mask
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
        elif op=='CSWAP':
            d=q[v[0]]&(q[v[1]]^q[v[2]]);q[v[1]]^=d;q[v[2]]^=d
    assert not stack and q==initial
    return out,dict(full_domain_inputs=N,phase_checks=records,changed=sum(r['changed']for r in records))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    src=Path(a.input);L=src.read_text().splitlines();out,report=transform(L);p=Path(a.output)
    p.with_suffix('.kmx').write_text('\n'.join(out)+'\n');c=km.Circuit('\n'.join(out)+'\n');c.to_file(p.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    report.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                  fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                  sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest())
    p.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='phase_checks'},flush=True)
if __name__=='__main__':main()
