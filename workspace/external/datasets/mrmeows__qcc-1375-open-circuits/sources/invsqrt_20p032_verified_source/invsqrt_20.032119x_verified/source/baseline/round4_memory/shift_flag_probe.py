"""Recover shift2 from the physically shifted word and stationary live wires."""
from pathlib import Path
import json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'qubit')]
from address_probe import states_at,N
import curvature_arbitrary_product as G

L=(ROOT/'round3_memory/scheduled57_late67_build67/l4_phasepark.logical.kmx').read_text().splitlines()
start=next(i for i,l in enumerate(L) if l=='CCX q64 q58 q69')
checkpoint=next(i for i in range(start,len(L)) if L[i]=='CX q46 q74')
q=states_at(L,checkpoint);full=(1<<N)-1
xs=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261030).integers(0,N,size=12288)])
idx=xs//8;bit=xs%8;smask=(1<<len(xs))-1;sigs=[]
for value in q:
    a=np.frombuffer(value.to_bytes((N+7)//8,'little'),dtype=np.uint8)
    sigs.append(int.from_bytes(np.packbits((a[idx]>>bit)&1,bitorder='little').tobytes(),'little'))
results=[]
for target in [64,41,60,65]:
    eligible=[i for i,v in enumerate(q) if v and i!=target]
    cols=[([-1],smask)]+[([i],sigs[i]) for i in eligible]
    cols += [([a,b],sigs[a]&sigs[b]) for j,a in enumerate(eligible) for b in eligible[:j]]
    basis={}
    for j,(_,v) in enumerate(cols):G.add(basis,v,1<<j)
    bad,coeff=G.reduce(sigs[target],basis);record=dict(target=target,rank=len(basis),representable_on_witnesses=not bad)
    if not bad:
        terms=[t for j,(t,_) in enumerate(cols) if coeff>>j&1];v=0
        for t in terms:
            if t==[-1]:v^=full
            elif len(t)==1:v^=q[t[0]]
            else:v^=q[t[0]]&q[t[1]]
        record.update(full_domain_exact=v==q[target],terms=terms,quadratic_terms=sum(len(t)==2 for t in terms))
    print({k:v for k,v in record.items() if k!='terms'},flush=True);results.append(record)
(ROOT/'round4_memory/shift_flag_probe.json').write_text(json.dumps(dict(checkpoint=checkpoint,results=results),indent=2)+'\n')
