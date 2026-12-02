#!/usr/bin/env python3
"""Park low-word lookup outputs only during the independent high-word phase.

The retained derivative/constant coefficients and the restored normalized
address encode each parked low-word bit.  A small exact parity-product
decoder rebuilds the bit at the end; its saved uniform HMR outcome controls
only a Z repair.  No new approximation or rotation is introduced.
"""
from pathlib import Path
import argparse, json, re, sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_phase','radical_newton','qubit','radical_linear','official/kickmix']:
    sys.path.insert(0,str(ROOT/d))
from address_probe import states_at,unpack,N,LW
from address_park import outer_runs
from implicit_curvature import parity_product_gates
import highword_parity_products as S
import parked_input_allocator as P

QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))

def boundaries(lines):
    rot=next(i for i,l in enumerate(lines) if l.startswith('Z_POW '))
    end1=max(i for i in range(rot) if lines[i].startswith('CSWAP q41 '))
    start=max(i for i in range(end1) if lines[i].startswith('CX q41 '))
    copy=qs(lines[start])[1]
    if lines[start-1]==f'R q{copy}':start-=1
    while lines[start-1].startswith(('HMR q20 ','HMR q21 ')):start-=1
    # The optional lookup-flag bridge places its short unpark sequence
    # between these address HMRs and the first phase-copy operation.
    for i in range(max(0,start-80),start):
        if lines[i].startswith(('HMR q20 ','HMR q21 ')):start=min(start,i)
    end=next(i+1 for i in range(rot,len(lines)) if lines[i].startswith('HMR ') and lines[i].split()[2]=='b8')
    return start,end

def checkpoint_tables(lines,start,end,targets):
    before=states_at(lines,start);after=states_at(lines,end)
    addr=sum(unpack(before[14+i]).astype(np.uint16)<<i for i in range(8))
    _,first=np.unique(addr,return_index=True)
    assert len(first)==256
    assert np.array_equal(addr[first],np.arange(256))
    touched=set(q for l in lines[start:end] for q in qs(l))
    eligible=[q for q in range(14,len(before)) if before[q] and before[q]==after[q]
              and (14<=q<22 or q not in touched)]
    assert set(targets)<=set(eligible),(targets,eligible)
    tables={}
    for q in eligible:
        bits=unpack(before[q]);values=bits[first]
        if not np.array_equal(bits,values[addr]):continue
        tables[q]=sum(int(v)<<i for i,v in enumerate(values))
    assert set(targets)<=set(tables)
    return before,after,tables

def transform(lines,indices=(19,),certificate=None,omit_lookup=False,sequential=False):
    start,end=boundaries(lines)
    word=outer_runs(lines)[0][2]
    targets=[word[i] for i in indices]
    assert not any(set(targets)&set(qs(l)) for l in lines[start:end])
    before,after,tables=checkpoint_tables(lines,start,end,targets)
    if certificate is None:
        old=S.ALL
        try:
            S.ALL=tables
            if sequential:
                stages=[]
                for j,t in enumerate(targets):
                    for k in range(5,9):
                        r=S.search([t],omit=targets[j+1:],products=k,tries=16000 if k==5 else 200,seed=3643313+j)
                        if 'relations' in r:break
                    else:raise ValueError('No exact sequential decoder')
                    stages.append(r)
                report={'targets':targets,'relations':[r['relations'][0] for r in stages],
                        'sequential_stages':stages,'verified_addresses':256}
            else:
                for k in range(5,9):
                    report=S.search(targets,omit=(),products=k,tries=1200 if k==5 else 200,seed=3643313)
                    if 'relations' in report:break
                else:raise ValueError('No exact decoder')
        finally:S.ALL=old
    else:
        report=certificate
        assert report['targets']==targets
    full=(1<<N)-1
    def parity(terms,state):
        out=0
        for q in terms:out^=full if q==-1 else state[q]
        return out
    for r in report['relations']:
        for state in (before,after):
            value=parity(r['linear'],state)
            for left,right in r['products']:value^=parity(left,state)&parity(right,state)
            assert value==state[r['target']],('decoder',r['target'])
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    park=[] if omit_lookup else [f'HMR q{q} b{bit+i}' for i,q in enumerate(targets)]
    restore=[]
    for i,r in enumerate(report['relations']):
        assert r['target']==targets[i]
        for left,right in r['products']:
            restore+=parity_product_gates(r['target'],left,right,[])
        for q in r['linear']:
            restore.append(f'X q{r["target"]}' if q==-1 else f'CX q{q} q{r["target"]}')
        if not omit_lookup:restore.append(f'Z q{r["target"]} if b{bit+i}')
    removed=set()
    if omit_lookup:
        for target in targets:
            last_erase=max((i for i in range(start) if lines[i].startswith(f'HMR q{target} ')),default=-1)
            for i in range(last_erase+1,start):
                v=qs(lines[i])
                if target not in v:continue
                assert lines[i].startswith(('X ','CX ','R ')) and v[-1]==target,(i,lines[i])
                removed.add(i)
    out=[l for i,l in enumerate(lines[:start]) if i not in removed]+park+lines[start:end]+restore+lines[end:]
    return out,{'start':start,'end':end,'parked_lowword_indices':list(indices),
                'targets':targets,'extra_toffolis':sum(len(r['products']) for r in report['relations']),
                'verified_inputs':N,'decoder':report,'omit_lookup':omit_lookup,
                'removed_lookup_writes':len(removed)}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--indices',default='19');ap.add_argument('--certificate',type=Path)
    ap.add_argument('--omit-lookup',action='store_true');ap.add_argument('--sequential',action='store_true');a=ap.parse_args()
    cert=json.loads(a.certificate.read_text()) if a.certificate else None
    if cert and 'decoder' in cert:cert=cert['decoder']
    out,meta=transform(a.input.read_text().splitlines(),tuple(map(int,a.indices.split(','))),cert,a.omit_lookup,a.sequential)
    a.output.write_text('\n'.join(out)+'\n');a.output.with_suffix('.phase_lword.json').write_text(json.dumps(meta,indent=2))
    colored,allocation=P.recolor(out);a.output.with_name(a.output.stem+'_allocated.kmx').write_text('\n'.join(colored)+'\n')
    import kickmix as km
    c=km.Circuit('\n'.join(colored)+'\n');c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    print({k:v for k,v in meta.items() if k!='decoder'},'Q',allocation['Q'],'staticT',c.operation_statistics().num_toffoli_like,flush=True)
