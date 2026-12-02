"""Test exact merged-phase features in the full quadratic live-wire span."""
from pathlib import Path
import json,re,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'qubit')]
from address_probe import states_at,N
import curvature_arbitrary_product as G

def main():
    L=(ROOT/'radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines()
    entry=next(i for i,l in enumerate(L) if l=='CCX q64 q58 q69')
    aftershift=next(i for i in range(entry,len(L)) if L[i]=='CX q46 q74')
    merged=np.load(ROOT/'round3_phase/merged_features.npz')['bits']
    old=np.load(ROOT/'phase/phase_data.npz')['bits']
    special=[]
    for j in range(28,35):
        different=np.flatnonzero(merged[:,j] != old[:,j-18])
        if len(different)<1000:special.extend(different.tolist())
    xs=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261028).integers(0,N,size=12288),special])
    idx=xs//8;bit=xs%8;mask=(1<<N)-1;samplemask=(1<<len(xs))-1
    targets=[]
    for j in range(18,36):
        targets.append((f'M{j}',merged[:,j]))
        if j<=28:targets.append((f'M{j}_XOR_low{j}',merged[:,j]^old[:,17+j]))
    ts={name:int.from_bytes(np.packbits(values[xs],bitorder='little').tobytes(),'little') for name,values in targets}
    records=[]
    for label,checkpoint in [('entry',entry),('after_shift2',aftershift)]:
        started=time.time();q=states_at(L,checkpoint);eligible=[i for i,v in enumerate(q) if v]
        sigs={}
        for i in eligible:
            data=np.frombuffer(q[i].to_bytes((N+7)//8,'little'),dtype=np.uint8)
            sigs[i]=int.from_bytes(np.packbits((data[idx]>>bit)&1,bitorder='little').tobytes(),'little')
        columns=[([-1],samplemask)]+[([i],sigs[i]) for i in eligible]
        columns += [([a,b],sigs[a]&sigs[b]) for j,a in enumerate(eligible) for b in eligible[:j]]
        basis={}
        for j,(terms,value) in enumerate(columns):G.add(basis,value,1<<j)
        results=[]
        for name,values in targets:
            remainder,coeff=G.reduce(ts[name],basis)
            record=dict(target=name,sample_representable=not remainder)
            if not remainder:
                terms=[columns[j][0] for j in range(len(columns)) if coeff>>j&1]
                actual=0
                for term in terms:
                    if term==[-1]:actual^=mask
                    elif len(term)==1:actual^=q[term[0]]
                    else:actual^=q[term[0]]&q[term[1]]
                expected=int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')
                record.update(full_domain_match=actual==expected,quadratic_terms=sum(len(t)==2 for t in terms),terms=terms)
            print(label,json.dumps({k:v for k,v in record.items() if k!='terms'}),flush=True);results.append(record)
        records.append(dict(label=label,checkpoint=checkpoint,eligible=eligible,rank=len(basis),samples=len(xs),results=results,seconds=time.time()-started))
    (ROOT/'round3_memory/phase_merged_quadratic_probe.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
