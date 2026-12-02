"""Test retaining one of the 127 parities of the seven early H bits."""
from pathlib import Path
import json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'qubit')]
from address_probe import states_at,N
import curvature_arbitrary_product as G

def main():
    L=(ROOT/'radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines()
    entry=next(i for i,l in enumerate(L) if l=='CCX q64 q58 q69')
    aftershift=next(i for i in range(entry,len(L)) if L[i]=='CX q46 q74')
    hentry=next(i for i,l in enumerate(L) if l=='HMR q20 b326')
    hq=states_at(L,hentry);hw=[54,55,37,64,38,56,60];h=[hq[q] for q in hw]
    merged=np.load(ROOT/'round3_phase/merged_features.npz')['bits']
    old=np.load(ROOT/'phase/phase_data.npz')['bits'];special=[]
    for j in range(28,35):
        different=np.flatnonzero(merged[:,j] != old[:,j-18])
        if len(different)<1000:special.extend(different.tolist())
    xs=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261028).integers(0,N,size=12288),special])
    idx=xs//8;bit=xs%8;mask=(1<<N)-1;samplemask=(1<<len(xs))-1
    def sig(value):
        data=np.frombuffer(value.to_bytes((N+7)//8,'little'),dtype=np.uint8)
        return int.from_bytes(np.packbits((data[idx]>>bit)&1,bitorder='little').tobytes(),'little')
    hs=[sig(v) for v in h]
    targets=[(f'H{j}',hs[j],h[j]) for j in range(7)]
    for j in range(18,35):
        full=int.from_bytes(np.packbits(merged[:,j],bitorder='little').tobytes(),'little')
        targets.append((f'M{j}',sig(full),full))
    records=[]
    for label,checkpoint in [('entry',entry),('after_shift2',aftershift)]:
        started=time.time();q=states_at(L,checkpoint);helper=len(q);eligible=[i for i,v in enumerate(q) if v];sigs={i:sig(q[i]) for i in eligible}
        columns=[([-1],samplemask)]+[([i],sigs[i]) for i in eligible]
        columns += [([a,b],sigs[a]&sigs[b]) for j,a in enumerate(eligible) for b in eligible[:j]]
        basis={}
        for j,(terms,value) in enumerate(columns):G.add(basis,value,1<<j)
        count=len(columns);baseline_rank=len(basis);results=[]
        for parity in range(1,128):
            helper_sig=0;helper_full=0
            for j in range(7):
                if parity>>j&1:helper_sig^=hs[j];helper_full^=h[j]
            extra=[([helper],helper_sig)]+[([helper,i],helper_sig&sigs[i]) for i in eligible]
            augmented=dict(basis)
            for j,(terms,value) in enumerate(extra,count):G.add(augmented,value,1<<j)
            found=[]
            for name,target_sig,target_full in targets:
                remainder,coeff=G.reduce(target_sig,augmented)
                if remainder:continue
                terms=[c[0] for j,c in enumerate(columns+extra) if coeff>>j&1];actual=0;values=q+[helper_full]
                for term in terms:
                    if term==[-1]:actual^=mask
                    elif len(term)==1:actual^=values[term[0]]
                    else:actual^=values[term[0]]&values[term[1]]
                found.append(dict(target=name,full_domain_match=actual==target_full,
                                  quadratic_terms=sum(len(t)==2 for t in terms),terms=terms))
            record=dict(parity=parity,source_wires=[hw[j] for j in range(7) if parity>>j&1],rank=len(augmented),found=found)
            if found:print(label,parity,json.dumps([{k:v for k,v in r.items() if k!='terms'} for r in found]),flush=True)
            results.append(record)
        records.append(dict(label=label,checkpoint=checkpoint,Hcheckpoint=hentry,Hwires=hw,helper_logical=helper,
                            eligible=eligible,baseline_rank=baseline_rank,samples=len(xs),results=results,seconds=time.time()-started))
    (ROOT/'round3_memory/phase_parity_helper_probe.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
