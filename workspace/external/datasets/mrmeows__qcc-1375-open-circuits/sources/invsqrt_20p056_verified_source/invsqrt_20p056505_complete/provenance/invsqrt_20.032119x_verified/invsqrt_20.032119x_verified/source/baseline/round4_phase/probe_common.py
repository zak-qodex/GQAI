"""Exact basis-state witnesses for round4 phase decoder experiments."""
from pathlib import Path
import sys,json,pickle,itertools,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'qubit')]
from address_probe import states_at,N
from address_park import outer_runs
import curvature_arbitrary_product as G
SOURCE=ROOT/'round3_memory/scheduled57_late67_build67/l4_phasepark.logical.kmx'

def add(basis,v,c):
    while v:
        k=v.bit_length()-1
        if k not in basis:basis[k]=(v,c);return True
        b,d=basis[k];v^=b;c^=d
    return False

def reduce(v,basis):
    c=0
    for k,(b,d) in sorted(basis.items(),reverse=True):
        if (v>>k)&1:v^=b;c^=d
    return v,c

def context():
    path=ROOT/'round4_phase/probe_context.pkl'
    if path.exists():return pickle.loads(path.read_bytes())
    L=SOURCE.read_text().splitlines();entry=L.index('CCX q64 q58 q69');after=L.index('CX q46 q74',entry)
    he=L.index('HMR q20 b326');hq=states_at(L,he);hw=[54,55,37,64,38,56,60]
    oe=outer_runs(L)[0][0];oq=states_at(L,oe);lw=outer_runs(L)[0][2]
    M=np.load(ROOT/'round3_phase/merged_features.npz')['bits'];old=np.load(ROOT/'phase/phase_data.npz')['bits'];special=[]
    for j in range(28,35):
        different=np.flatnonzero(M[:,j]!=old[:,j-18])
        if len(different)<1000:special.extend(different.tolist())
    xs=np.unique(np.r_[np.arange(4096),np.random.default_rng(20261029).integers(0,N,size=12288),special])
    idx=xs//8;bit=xs%8;fullmask=(1<<N)-1;smask=(1<<len(xs))-1
    def sig(v):
        b=np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8)
        return int.from_bytes(np.packbits((b[idx]>>bit)&1,bitorder='little').tobytes(),'little')
    targets={f'M{j}':int.from_bytes(np.packbits(M[:,j],bitorder='little').tobytes(),'little') for j in range(18,33)}
    for j in range(19,32):
        oldlo=old[:,17+j] if j<29 else np.zeros(N,dtype=np.uint8)
        vals=M[:,j]^old[:,j-18]^oldlo
        targets[f'C{j}']=int.from_bytes(np.packbits(vals,bitorder='little').tobytes(),'little')
    for j,q in enumerate(hw):targets[f'H{j}']=hq[q]
    data=dict(source=str(SOURCE),samples=xs.tolist(),smask=smask,fullmask=fullmask,Hcheckpoint=he,Hwires=hw,Hfull=[hq[q] for q in hw],Hsig=[sig(hq[q]) for q in hw],early_full=hq,early_sig=[sig(v) for v in hq],outer_checkpoint=oe,Lwires=lw,Lfull=[oq[q] for q in lw],Lsig=[sig(oq[q]) for q in lw],targets=targets,target_sig={k:sig(v) for k,v in targets.items()},points=[])
    for label,cp in [('entry',entry),('after_shift2',after)]:
        q=states_at(L,cp);eligible=[i for i,v in enumerate(q) if v];qs={i:sig(q[i]) for i in eligible}
        columns=[([-1],smask)]+[([i],qs[i]) for i in eligible]
        columns += [([a,b],qs[a]&qs[b]) for j,a in enumerate(eligible) for b in eligible[:j]]
        basis={}
        for k,(_,v) in enumerate(columns):add(basis,v,1<<k)
        data['points'].append(dict(label=label,checkpoint=cp,q=q,eligible=eligible,sigs=qs,columns=columns,basis=basis,target_reduced={k:reduce(v,basis)[0] for k,v in data['target_sig'].items()}))
    path.write_bytes(pickle.dumps(data));return data

def certify(data,point,extra,extra_full,target,coef):
    columns=point['columns'];basis=point['basis'];sample=data['target_sig'][target]
    chosen=[];value=data['targets'][target]
    for j,(terms,v) in enumerate(extra):
        if (coef>>j)&1:sample^=v;value^=extra_full[j];chosen.append(terms)
    rem,c=reduce(sample,basis);assert not rem
    terms=[t for j,(t,v) in enumerate(columns) if(c>>j)&1]
    q=point['q']
    for term in terms:
        if term==[-1]:value^=data['fullmask']
        elif len(term)==1:value^=q[term[0]]
        else:value^=q[term[0]]&q[term[1]]
    return dict(target=target,full_domain_match=value==0,quadratic_terms=terms,extra_terms=chosen)
