#!/usr/bin/env python3
"""Advance a repair phase after its random predicate's last definition.

Every accepted phase has an exact affine/quadratic representation over all
legal inputs at the new point.  Its measurement predicate is already live
there and has no writes before the old point.  Internal random outcomes of a
removed block are replayed if required by the remaining circuit.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,time
import numpy as np
import phase_cone as P
import defer_phase as D


def collect(lines,sample):
    nq=1+max(P.qs('\n'.join(lines)))
    state,_=D.initial(nq,sample)
    initial=state.copy()
    stack=[]
    bounds={}
    for i,line in enumerate(lines):
        if line.startswith('PUSH_CONDITION'):stack.append(i)
        elif line.startswith('POP_CONDITION'):
            start=stack.pop()
            if not stack and not any(g.startswith('PUSH_CONDITION') for g in lines[start+1:i]):
                bounds[start]=i
    latest={}
    records=[]
    for i,line in enumerate(lines):
        op=line.split()[0]
        if i in bounds:
            stop=bounds[i]
            cost=sum(g.split()[0]in ['CCX','CCZ','CSWAP']for g in lines[i+1:stop])
            if cost:
                phases,proof=P.phase_of_block(lines,i,stop,state)
                if phases is not None and set(phases)=={None}:
                    bit=int(P.BRE.findall(line)[0])
                    records.append(dict(first=i,stop=stop,cost=cost,target=phases[None],
                                        bit=bit,available_after=latest.get(bit,-1)+1,
                                        proof=proof,kind='block'))
        elif op=='CCZ' and not stack:
            bit=int(P.BRE.findall(line)[0]) if ' if 'in line else None
            target=P.MASK
            for q in P.qs(line):target&=state[q]
            records.append(dict(first=i,stop=i,cost=1,target=target,bit=bit,
                                available_after=latest.get(bit,-1)+1 if bit is not None else 0,
                                proof={},kind='gate'))
        if op=='PUSH_CONDITION':stack.append(state.copy())
        elif op=='POP_CONDITION':assert stack.pop()==state,i
        else:
            if ' if 'in line and op in ['X','CX','CCX','CSWAP','SWAP','R','HMR']:
                raise AssertionError(('conditional basis unsupported',i,line))
            P.basis_step(state,line)
        if op=='HMR':latest[int(line.split()[2][1:])]=i
        elif op in ['BIT_STORE0','BIT_STORE1','BIT_INVERT']:latest[int(line.split()[1][1:])]=i
    assert not stack and state==initial
    for r in records:r['signature']=D.signature(r['target'],sample)
    return records,nq


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--quadratic-stride',type=int,default=8)
    a=ap.parse_args()
    lines=a.input.read_text().splitlines()
    started=time.monotonic()
    sample=np.unique(np.r_[np.arange(1024),np.random.default_rng(665003).integers(0,P.N,size=4096)])
    pending,nq=collect(lines,sample)
    print('CANDIDATES',len(pending),flush=True)
    state,sig=D.initial(nq,sample)
    sigmask=(1<<len(sample))-1
    stack=[]
    found=[]
    checkpoints=0
    for i,line in enumerate(lines):
        op=line.split()[0]
        if op=='PUSH_CONDITION':stack.append(state.copy())
        elif op=='POP_CONDITION':assert stack.pop()==state,i
        else:P.basis_step(state,line);D.sig_step(sig,line,sigmask)
        if stack or op not in ['CCX','CSWAP','HMR','SWAP','POP_CONDITION']:
            continue
        eligible=[r for r in pending if r['available_after']<=i+1<=r['first']]
        if not eligible:continue
        checkpoints+=1
        quadratic=checkpoints%a.quadratic_stride==0
        basis,features=D.rows(state,sig,len(sample),quadratic)
        for r in eligible:
            terms=D.solve(basis,features,r['signature'],r['target'],state)
            if terms is None:continue
            r.update(checkpoint=i+1,terms=terms,quadratic=quadratic)
            found.append(r)
            pending=[other for other in pending if other['first']!=r['first']]
            print('ADVANCE',r['first'],'->',i+1,'cost',r['cost'],'terms',len(terms),flush=True)
        if checkpoints%256==0:
            print('CHECK',i,'eligible',len(eligible),'found',len(found),'seconds',round(time.monotonic()-started,2),flush=True)
    inserts={}
    starts={r['first']:r for r in found}
    for r in found:
        suffix=''if r['bit'] is None else f' if b{r["bit"]}'
        gates=[('NEG'if not t else ('Z'if len(t)==1 else 'CZ')+' '+' '.join(f'q{q}'for q in t))+suffix for t in r['terms']]
        inserts.setdefault(r['checkpoint'],[]).extend(gates)
    out=[]
    i=0
    while i<len(lines):
        out+=inserts.get(i,[])
        if i in starts:
            r=starts[i]
            replay=r['proof'].get('classical_replay',[])
            if replay:out+=[lines[i]]+replay+[lines[r['stop']]]
            i=r['stop']+1
        else:out.append(lines[i]);i+=1
    out+=inserts.get(len(lines),[])
    text='\n'.join(out)+'\n'
    a.output.with_suffix('.kmx').write_text(text)
    c=P.km.Circuit(text)
    c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    stats=c.operation_statistics()
    for r in found:r.pop('target');r.pop('signature')
    report=dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,
                fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                full_domain_inputs=P.N,changed=len(found),saved_static_toffolis=sum(r['cost']for r in found),
                replacements=found,seconds=time.monotonic()-started)
    a.output.with_suffix('.json.gz').write_bytes(gzip.compress((json.dumps(report,indent=2)+'\n').encode(),mtime=0))
    print(json.dumps({k:v for k,v in report.items()if k!='replacements'},indent=2),flush=True)


if __name__=='__main__':main()
