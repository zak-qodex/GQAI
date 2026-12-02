"""Exact necessary-condition sieve for a late product-of-parities helper.

A bank of parity checks annihilates every quadratic live-wire feature. For a
helper h=A(q)B(q), the new quadratic decoder columns are h*q_i, hence cubic
in the original wires. Failure in the parity-check image certifies failure
in the full witness system. Every surviving relation is reconstructed from
the full witness system and checked on all legal inputs.
"""
from probe_common import *
import random,hashlib

def parity(values,inds):
    out=0
    for q in inds:out ^= values[q]
    return out

def sig(v,checks):
    out=0
    for j,h in enumerate(checks):out |= ((v&h).bit_count()&1)<<j
    return out

def checks_for(pt,ns,seed=6172):
    basis=pt['basis'];free=[i for i in range(ns)if i not in basis]
    rng=random.Random(seed);critical=[]
    for v in pt['target_reduced'].values():
        for _ in range(4):
            if not v:break
            f=(v&-v).bit_length()-1;v ^= 1<<f
            if f not in critical:critical.append(f)
    chosen=critical[:96];chosen+=rng.sample([f for f in free if f not in chosen],min(128-len(chosen),len(free)-len(chosen)));checks=[];asc=sorted(basis.items())
    for f in chosen:
        h=1<<f
        for p,(b,c) in asc:
            if (h&b).bit_count()&1:h ^= 1<<p
        assert all((h&b).bit_count()%2==0 for _,(b,c) in asc)
        checks.append(h)
    return checks,chosen

def main(output_name='late_cubic_probe'):
    data=context();records=[]
    wanted=[f'M{j}'for j in range(18,31)]+[f'H{j}'for j in range(7)]+[f'C{j}'for j in range(19,31)]
    for pt in data['points']:
        t0=time.time();eligible=pt['eligible'];qs=pt['sigs'];checks,check_free=checks_for(pt,len(data['samples']))
        targets={name:sig(data['target_sig'][name],checks)for name in wanted};assert all(targets.values())
        print('POINT',pt['label'],'live',len(eligible),'base_rank',len(pt['basis']),'checks',len(checks),flush=True)
        triples={}
        for ix,a in enumerate(eligible):
            for iy,b in enumerate(eligible[:ix]):
                pair=qs[a]&qs[b]
                for c in eligible[:iy]:triples[(c,b,a)]=sig(pair&qs[c],checks)
        print('TRIPLES',len(triples),'seconds',time.time()-t0,flush=True)
        def columns(A,B):
            out=[]
            for q in eligible:
                v=0
                for a in A:
                    for b in B:
                        if len({a,b,q})==3:v ^= triples[tuple(sorted((a,b,q)))]
                out.append(v)
            return out
        helpers=[];seen=set()
        def helper(A,B,label):
            A=tuple(sorted(set(A)));B=tuple(sorted(set(B)))
            key=tuple(sorted((A,B)))
            if not A or not B or key in seen:return
            seen.add(key);helpers.append((A,B,label))
        # Every individual-wire pair.
        for i,a in enumerate(eligible):
            for b in eligible[:i]:helper([a],[b],'wire_pair')
        # Product of an exponent-flag parity and any live wire/parity.
        flags=pt.get('flags',[41,64,60,65])
        flagpar=[tuple(flags[j]for j in range(4)if mask>>j&1)for mask in range(1,16)]
        for A in flagpar:
            for q in eligible:helper(A,[q],'flag_parity_wire')
        for i,A in enumerate(flagpar):
            for B in flagpar[:i]:helper(A,B,'flag_parities')
        lw=data['Lwires']
        adj=[(lw[i],lw[i+1])for i in range(len(lw)-1)if lw[i]in qs and lw[i+1]in qs]
        for A in flagpar:
            for B in adj:helper(A,B,'flag_parity_adjacent_L')
        # Local parity basis changes on any wire, not only the flags.
        for a in eligible:
            for B in adj:helper([a],B,'wire_adjacent_L')
        print('HELPERS',len(helpers),flush=True)
        found=[];sieved=0;full_witness_survivors=0
        for ix,(A,B,label) in enumerate(helpers):
            cb={}
            for j,v in enumerate(columns(A,B)):add(cb,v,1<<j)
            names=[]
            for name,t in targets.items():
                rem,coeff=reduce(t,cb)
                if not rem:names.append(name)
            if names:
                sieved += len(names);hs=parity(qs,A)&parity(qs,B);hf=parity(pt['q'],A)&parity(pt['q'],B)
                extra=[(['late',list(A),list(B),q],hs&qs[q])for q in eligible]
                exfull=[hf&pt['q'][q]for q in eligible]
                pb={}
                for j,(_,v) in enumerate(extra):add(pb,reduce(v,pt['basis'])[0],1<<j)
                for name in names:
                    rem,coeff=reduce(pt['target_reduced'][name],pb)
                    if rem:continue
                    full_witness_survivors+=1;rec=certify(data,pt,extra,exfull,name,coeff)
                    rec.update(left=list(A),right=list(B),family=label)
                    print('FOUND',pt['label'],{k:v for k,v in rec.items()if k not in ['quadratic_terms','extra_terms']},'quadterms',len(rec['quadratic_terms']),'cubicterms',len(rec['extra_terms']),flush=True);found.append(rec)
            if ix%500==499:print('progress',ix+1,'survivors',len(found),'seconds',time.time()-t0,flush=True)
        records.append(dict(point=pt['label'],checkpoint=pt['checkpoint'],base_rank=len(pt['basis']),sample_count=len(data['samples']),check_free_positions=check_free,helper_count=len(helpers),sieve_survivors=sieved,witness_survivors=full_witness_survivors,found=found,seconds=time.time()-t0))
        (ROOT/f'round4_phase/{output_name}.json').write_text(json.dumps(records,indent=2))
if __name__=='__main__':main()
