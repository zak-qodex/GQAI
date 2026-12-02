#!/usr/bin/env python3
"""Restore an omitted coefficient after the final q16 curvature-address use.

The first derivative word is still unchanged at this checkpoint.  The
curvature coefficients supply enough additional table functions to decode
the omitted low-word bit without any of the six parked address inputs.
"""
from pathlib import Path
import argparse,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_phase','radical_newton','qubit','radical_linear','official/kickmix']:
    sys.path.insert(0,str(ROOT/d))
from address_probe import states_at,unpack,N
from address_park import outer_runs
from implicit_curvature import parity_product_gates
from phase_lword_park import boundaries,qs
import highword_parity_products as S
import parked_input_allocator as P

def decoder_gates(report):
    gates=[]
    for r in report['relations']:
        for a,b in r['products']:gates+=parity_product_gates(r['target'],a,b,[])
        for q in r['linear']:
            gates.append(f'X q{r["target"]}' if q==-1 else f'CX q{q} q{r["target"]}')
    return gates

def checkpoints(lines,early):
    start,end=boundaries(lines)
    old=decoder_gates(early)
    assert lines[end:end+len(old)]==old,('old_decoder_not_found',end,len(old))
    outer=outer_runs(lines)[0][0]
    late=next(i+1 for i in range(end+len(old),outer) if lines[i].startswith('HMR q16 '))
    return start,end,late,old

def fit(lines,early,indices=None,exclude=(),sequential=False):
    start,end,late,old=checkpoints(lines,early)
    initial=states_at(lines,start);state=states_at(lines,late)
    addr=sum(unpack(initial[14+i]).astype(np.uint16)<<i for i in range(8))
    _,first=np.unique(addr,return_index=True);assert len(first)==256
    tables={}
    for q,value in enumerate(state):
        if not value:continue
        bits=unpack(value);values=bits[first]
        if np.array_equal(bits,values[addr]):tables[q]=sum(int(v)<<i for i,v in enumerate(values))
    targets=early['targets'] if indices is None else [outer_runs(lines)[0][2][j] for j in indices]
    assert set(targets)<=set(tables)
    for q in exclude:tables.pop(q,None)
    assert not set(range(16,22))&set(tables)
    oldall=S.ALL
    try:
        S.ALL=tables
        if sequential:
            stages=[]
            for j,t in enumerate(targets):
                for k in [5,6,7,8]:
                    r=S.search([t],omit=targets[j+1:],products=k,tries=18000 if k==5 else 150,seed=1337451+j)
                    if 'relations' in r:break
                else:raise ValueError('No late sequential coefficient decoder')
                stages.append(r)
            report={'targets':targets,'relations':[r['relations'][0] for r in stages],
                    'sequential_stages':stages,'verified_addresses':256}
        else:
            for k in [5,6,7,8]:
                report=S.search(targets,omit=(),products=k,tries=1000 if k==5 else 150,seed=1337451)
                if 'relations' in report:break
            else:raise ValueError('No late coefficient decoder')
    finally:S.ALL=oldall
    validate(state,report)
    return report,dict(source_start=start,old_restore=end,new_restore=late,
                       targets=targets,available_table_signals=sorted(tables),verified_inputs=N)

def validate(state,report):
    full=(1<<N)-1
    def parity(terms):
        out=0
        for q in terms:out^=full if q==-1 else state[q]
        return out
    for r in report['relations']:
        value=parity(r['linear'])
        for a,b in r['products']:value^=parity(a)&parity(b)
        assert value==state[r['target']],r['target']

def transform(lines,early,late_report):
    start,end,late,old=checkpoints(lines,early)
    targets=set(early['targets'])
    assert late_report['targets']==early['targets']
    validate(states_at(lines,late),late_report)
    assert not any(targets&set(qs(l)) for l in lines[end+len(old):late]),'Curvature decoder still uses omitted coefficient'
    gates=decoder_gates(late_report)
    out=lines[:end]+lines[end+len(old):late]+gates+lines[late:]
    return out,dict(old_restore=end,new_restore=late,targets=sorted(targets),verified_inputs=N,
                    old_toffolis=sum(len(r['products']) for r in early['relations']),
                    new_toffolis=sum(len(r['products']) for r in late_report['relations']))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--early',type=Path,default=ROOT/'radical_linear/both_reflect_lookup_phasepark_l1_omit.phase_lword.json')
    ap.add_argument('--certificate',type=Path);ap.add_argument('--fit-only',action='store_true')
    ap.add_argument('--indices');ap.add_argument('--exclude',default='');ap.add_argument('--sequential',action='store_true');a=ap.parse_args()
    lines=a.input.read_text().splitlines();early=json.loads(a.early.read_text());early=early.get('decoder',early)
    if a.certificate:
        report=json.loads(a.certificate.read_text());report=report.get('decoder',report)
    else:
        indices=None if a.indices is None else tuple(map(int,a.indices.split(',')))
        exclude=() if not a.exclude else tuple(map(int,a.exclude.split(',')))
        report,meta=fit(lines,early,indices,exclude,a.sequential)
        a.output.with_suffix('.late_lword.json').write_text(json.dumps(dict(meta,decoder=report),indent=2))
        print(meta,'Toff',sum(len(r['products']) for r in report['relations']),flush=True)
    if not a.fit_only:
        out,meta=transform(lines,early,report);a.output.write_text('\n'.join(out)+'\n')
        a.output.with_suffix('.delay.json').write_text(json.dumps(meta,indent=2))
        colored,allocation=P.recolor(out);a.output.with_name(a.output.stem+'_allocated.kmx').write_text('\n'.join(colored)+'\n')
        import kickmix as km
        c=km.Circuit('\n'.join(colored)+'\n');c.to_file(a.output.with_suffix('.kmb'),format='kmb')
        print(meta,'Q',allocation['Q'],'staticT',c.operation_statistics().num_toffoli_like,flush=True)
