#!/usr/bin/env python3
"""Retiming of individual cubic phases with full-domain exact certificates.

Capture only predicates made from existing random measurement outcomes.
No input function is measured or used as a classical branch.  At a later
unconditional checkpoint, emit a certified affine/quadratic phase on the
live computational wires instead of the original CCZ.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,time
import numpy as np
import phase_cone as P
import defer_phase as D


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--quadratic-stride',type=int,default=8)
    a=ap.parse_args()
    lines=a.input.read_text().splitlines()
    nq=1+max(P.qs('\n'.join(lines)))
    next_bit=1+max(map(int,P.BRE.findall('\n'.join(lines))))
    sample=np.unique(np.r_[np.arange(1024),np.random.default_rng(665018).integers(0,P.N,size=4096)])
    state,sig=D.initial(nq,sample)
    initial=state.copy()
    sigmask=(1<<len(sample))-1
    stack=[]
    pending=[]
    found=[]
    checkpoints=0
    started=time.monotonic()
    for i,line in enumerate(lines):
        op=line.split()[0]
        if op=='CCZ':
            target=P.MASK
            for q in P.qs(line):target&=state[q]
            pending.append(dict(first=i,target=target,signature=D.signature(target,sample),
                                old=line,conditional=bool(stack or ' if 'in line),
                                depth=len(stack)))
        if op=='PUSH_CONDITION':stack.append(state.copy())
        elif op=='POP_CONDITION':assert stack.pop()==state,i
        else:
            if ' if 'in line and op in ['X','CX','CCX','CSWAP','SWAP','R','HMR']:
                raise AssertionError(('conditional basis unsupported',i,line))
            P.basis_step(state,line)
            D.sig_step(sig,line,sigmask)
        if stack or not pending or op not in ['CCX','CSWAP','HMR','SWAP','POP_CONDITION','CCZ']:
            continue
        checkpoints+=1
        quadratic=checkpoints%a.quadratic_stride==0
        basis,features=D.rows(state,sig,len(sample),quadratic)
        keep=[]
        for rec in pending:
            terms=D.solve(basis,features,rec['signature'],rec['target'],state)
            if terms is None:
                keep.append(rec)
                continue
            rec.update(checkpoint=i+1,terms=terms,quadratic=quadratic)
            if rec['conditional']:
                rec['fresh_bit']=next_bit
                next_bit+=1
            found.append(rec)
            print('DEFER_CCZ',rec['first'],'->',i+1,'conditional',rec['conditional'],'terms',len(terms),flush=True)
        pending=keep
        if checkpoints%256==0:
            print('CHECK',i,'pending',len(pending),'found',len(found),'seconds',round(time.monotonic()-started,2),flush=True)
    assert not stack and state==initial
    bystart={r['first']:r for r in found}
    inserts={}
    for r in found:
        suffix=f' if b{r["fresh_bit"]}' if r['conditional'] else ''
        gates=[('NEG'if not t else ('Z'if len(t)==1 else 'CZ')+' '+' '.join(f'q{q}'for q in t))+suffix for t in r['terms']]
        inserts.setdefault(r['checkpoint'],[]).extend(gates)
    initializers=[f'BIT_STORE0 b{r["fresh_bit"]}'for r in found if r['conditional']]
    out=[]
    initialized=False
    for i,line in enumerate(lines):
        if not initialized and not line.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):
            out+=initializers
            initialized=True
        out+=inserts.get(i,[])
        if i in bystart:
            r=bystart[i]
            if r['conditional']:
                suffix=' if '+line.split(' if ')[1] if ' if 'in line else ''
                out.append(f'BIT_INVERT b{r["fresh_bit"]}'+suffix)
        else:out.append(line)
    out+=inserts.get(len(lines),[])
    text='\n'.join(out)+'\n'
    a.output.with_suffix('.kmx').write_text(text)
    c=P.km.Circuit(text)
    c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    s=c.operation_statistics()
    for r in found:r.pop('target');r.pop('signature')
    report=dict(source_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),
                circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                full_domain_inputs=P.N,changed=len(found),replacements=found,
                unresolved=[dict(first=r['first'],old=r['old'])for r in pending],
                seconds=time.monotonic()-started)
    a.output.with_suffix('.json.gz').write_bytes(gzip.compress((json.dumps(report,indent=2)+'\n').encode(),mtime=0))
    print(json.dumps({k:v for k,v in report.items()if k not in ['replacements','unresolved']},indent=2),flush=True)


if __name__=='__main__':main()
