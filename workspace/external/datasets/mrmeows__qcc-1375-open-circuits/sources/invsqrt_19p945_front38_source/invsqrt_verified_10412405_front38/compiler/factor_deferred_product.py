"""Remove a separated product by combining its control at a later equal use.

The canonical physical products have the same common control and their
resulting graph directions are used only through XOR.  This compiler recovers
the combined control as a free affine parity of the current live functions.
Every quantum endpoint and independent measurement phase is checked on the
complete legal domain before emitting a circuit.
"""
from pathlib import Path
import sys,json,hashlib,time,argparse,itertools,bisect
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'compiler'))
import factor_late_curvature as F
I=F.I;P=I.P
sys.path.insert(0,str(F.B/'qubit'))
from implicit_curvature import parity_product_gates
from partial_merge_probe import basis,solve

def quadratic_repair(q,target,excluded):
    """Find a small-domain candidate, then prove its full-domain truth exactly."""
    wires=[w for w,v in enumerate(q) if w not in excluded and v]
    terms=[()]+[(w,) for w in wires]+list(itertools.combinations(wires,2))
    points=np.unique(np.r_[np.arange(512,dtype=np.int64),np.random.default_rng(85002).integers(0,P.N,1024,dtype=np.int64)])
    blobs={w:np.frombuffer(q[w].to_bytes((P.N+7)//8,'little'),dtype=np.uint8) for w in wires}
    target_blob=np.frombuffer(target.to_bytes((P.N+7)//8,'little'),dtype=np.uint8)
    for retry in range(10):
        def sample(blob):return int.from_bytes(np.packbits((blob[points>>3]>>(points&7))&1,bitorder='little').tobytes(),'little')
        sig={w:sample(blob) for w,blob in blobs.items()};mask=(1<<len(points))-1
        cols=[mask]+[sig[w] for w in wires]+[sig[a]&sig[b] for a,b in itertools.combinations(wires,2)]
        co=solve(basis(cols),sample(target_blob))
        if co is None:return None
        selected=[terms[j] for j in range(len(terms)) if co>>j&1]
        actual=0
        for term in selected:
            v=P.MASK
            for w in term:v&=q[w]
            actual^=v
        delta=actual^target
        if not delta:return selected
        extra=[]
        for k in range(64):
            if not delta:break
            j=(delta&-delta).bit_length()-1;extra.append(j);delta&=delta-1
        points=np.unique(np.r_[points,extra])
    return None

def cached_product_body(L,first,second,endpoint,entry,g0,g1,x):
    """Park the control in free affine-redundant physical slots as needed."""
    q=entry.copy();body=[];moves=[];cache=None;restore=[]
    uses={w:[] for w in range(len(q))};writes={w:[] for w in range(len(q))}
    def changed(line):
        w=I.B.qs(line);op=line.split()[0]
        if op in ('X','R','HMR'):return set(w[:1])
        if op in ('CX','CCX'):return {w[-1]}
        if op=='SWAP':return set(w)
        if op=='CSWAP':return set(w[1:])
        return set()
    for j in range(first,second+1):
        for w in I.B.qs(L[j]):uses[w].append(j)
        for w in changed(L[j]):writes[w].append(j)
    def emit(line):body.append(line);P.basis_step(q,line)
    def parity_clear(w,terms):
        for parent in terms:emit(f'X q{w}' if parent==-1 else f'CX q{parent} q{w}')
    def next_event(events,w,j):
        k=bisect.bisect_left(events[w],j)
        return events[w][k] if k<len(events[w]) else second+1
    def choose(j):
        avoid=set(I.B.qs(L[j]))|set(t for t in restore if t!=-1)|({cache} if cache is not None else set())
        targets=[w for w in range(len(q)) if w not in avoid]
        parents=[w for w in range(len(q)) if w!=cache and w not in changed(L[j])]
        options=[]
        def add(w,ts):
            if w in ts:return
            horizon=min([next_event(uses,w,j)]+[next_event(writes,p,j) for p in ts if p!=-1])
            options.append((horizon,-len(ts),-w,w,ts))
        value_targets={}
        for w in targets:
            value_targets.setdefault(q[w],[]).append(w)
            if q[w]==0:add(w,[])
            elif q[w]==P.MASK:add(w,[-1])
        for p in parents:
            for w in value_targets.get(q[p],[]):add(w,[p])
            for w in value_targets.get(q[p]^P.MASK,[]):add(w,[-1,p])
        if not options:
            for p,r in itertools.combinations(parents,2):
                v=q[p]^q[r]
                for w in value_targets.get(v,[]):add(w,[p,r])
                for w in value_targets.get(v^P.MASK,[]):add(w,[-1,p,r])
        assert options,('No free affine-redundant physical slot',j)
        *_,w,ts=max(options);return w,ts
    for j in range(first,second+1):
        if cache is None:
            cache,restore=choose(j);parity_clear(cache,restore)
            a,b,t=I.B.qs(L[first]);left=a if q[a]==g0 else b;assert q[left]==g0
            emit(f'CX q{left} q{cache}');moves.append({'line':j,'to':cache,'parked_value_parity':restore.copy()})
        elif cache in I.B.qs(L[j]) or set(p for p in restore if p!=-1)&changed(L[j]):
            new,terms=choose(j);parity_clear(new,terms);old=cache
            emit(f'SWAP q{cache} q{new}');parity_clear(cache,restore)
            cache,restore=new,terms;moves.append({'line':j,'from':old,'to':cache,'parked_value_parity':restore.copy()})
        if j==first:continue
        if j==second:
            a,b,t=I.B.qs(L[j]);left=a if q[a]==g1 else b;assert q[left]==g1
            emit(f'CX q{cache} q{left}');emit(L[j]);emit(f'CX q{cache} q{left}')
        else:emit(L[j])
    assert q[cache]==g0
    repair=quadratic_repair(q,g0,{cache});assert repair is not None,'No Clifford erasure for retained control'
    bit=7801;emit(f'HMR q{cache} b{bit}')
    for term in repair:
        op='NEG' if not term else 'Z' if len(term)==1 else 'CZ'
        emit(op+(' '+' '.join(f'q{w}' for w in term) if term else '')+f' if b{bit}')
    parity_clear(cache,restore)
    for line in L[second+1:endpoint]:emit(line)
    return body,dict(additional_qubits=0,additional_HMR=1,cache_moves=moves,cache_erasure_quadratic_terms=repair,
                     all_added_cache_HMR_fixups_Clifford=True)

def apply(L,canonical_first,canonical_second):
    canonical=(F.R/'invsqrt.kmx').read_text().splitlines()
    ref=I.full_at(canonical,canonical_first);p=I.B.qs(canonical[canonical_first]);first_values=[ref[w] for w in p[:2]]
    for line in canonical[canonical_first:canonical_second]:P.basis_step(ref,line)
    p=I.B.qs(canonical[canonical_second]);second_values=[ref[w] for w in p[:2]]
    common=set(first_values)&set(second_values);assert len(common)==1
    x=next(iter(common));g0=next(v for v in first_values if v!=x);g1=next(v for v in second_values if v!=x)
    endpoint=next(i+9 for i,l in enumerate(L) if l.startswith('HMR ') and l.endswith(' b223'))
    scanstart=endpoint-1300;q=I.full_at(L,scanstart);hits={0:[],1:[]};entry=None
    for j in range(scanstart,endpoint):
        if L[j].startswith('CCX '):
            a,b,t=I.B.qs(L[j]);v={q[a],q[b]}
            for k,g in enumerate((g0,g1)):
                if v=={g,x}:
                    hits[k].append((j,a,b,t))
                    if k==0:entry=q.copy()
        P.basis_step(q,L[j])
    assert all(len(v)==1 for v in hits.values()),hits
    first,a,b,t=hits[0][0];second,c,d,u=hits[1][0];assert first<second<endpoint
    q=entry.copy()
    for l in L[first+1:second]:P.basis_step(q,l)
    available=[-1]+[w for w in range(len(q)) if w!=u]
    co=solve(basis([P.MASK]+[q[w] for w in available[1:]]),g0^g1)
    if co is not None:
        left=[w for j,w in enumerate(available) if co>>j&1]
        right=c if q[c]==x else d;assert q[right]==x
        product=parity_product_gates(u,left,[right],[])
        body=L[first+1:second]+product+L[second+1:endpoint]
        details=dict(combined_control_affine_parity=left,common_control=right,target=u,additional_qubits=0,additional_HMR=0)
    else:body,details=cached_product_body(L,first,second,endpoint,entry,g0,g1,x)
    oq,op=F.simulate(entry,L[first:endpoint]);nq,np=F.simulate(entry,body)
    assert oq==nq,[(i,(a^b).bit_count()) for i,(a,b) in enumerate(zip(oq,nq)) if a!=b]
    assert op==np,'Independent HMR phase differs'
    out=L[:first]+body+L[endpoint:]
    return out,dict(status='EXACT_ALL_LEGAL_INPUTS_AND_ALL_INDEPENDENT_HMR_PHASES_PASS',official_verifier=False,all_legal_inputs=P.N,
                    canonical_product_lines=[canonical_first,canonical_second],source_product_lines=[first,second],source_interval=[first,endpoint],
                    existing_normalization_tail_bytes_preserved=True,unconditional_Toffoli_saving=1,**details)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--first',type=int,default=31738);ap.add_argument('--second',type=int,default=31835);a=ap.parse_args();tic=time.monotonic()
    output,proof=apply(a.source.read_text().splitlines(),a.first,a.second)
    txt='\n'.join(output)+'\n';a.output.with_suffix('.kmx').write_text(txt)
    circuit=I.km.Circuit(txt);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=circuit.operation_statistics()
    proof.update(source_path=str(a.source),source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),
                 kmx_sha256=hashlib.sha256(txt.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                 Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),seconds=time.monotonic()-tic)
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)

if __name__=='__main__':main()
