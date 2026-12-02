"""Exact coefficient lookup via temporary AND features and quadratic decoders.

All temporary features live in future coefficient slots. They are erased in
reverse creation order, with random X measurements and exact parity-CZ
repairs while their defining parents remain available. Every completed
coefficient becomes a new decoder feature. No numerical approximation occurs.
"""
from pathlib import Path
import argparse,gzip,hashlib,itertools,json,random,re,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ('radical_phase','radical_norm','round3_arithmetic','qubit','official/kickmix')]
import address_quadratic as A
import anf_qrom as ANF
import borrow_allocator as B
from implicit_curvature import parity_product_gates,phase_parity_product
import kickmix as km
F=(1<<256)-1
INPUTS={14+j:sum(1<<a for a in range(256)if a>>j&1)for j in range(8)}

def parity(mask,values):
    result=0
    while mask:
        bit=mask&-mask;result^=values[bit.bit_length()-1];mask^=bit
    return result

def fullquad(values):
    base={}
    for v in [F]+values:A.add(base,v,0)
    for i,a in enumerate(values):
        for b in values[:i]:A.add(base,a&b,0)
    return base

def bootstrap(count,seed,tries=64):
    rng=random.Random(seed);values=list(INPUTS.values());features=[]
    lin={};A.add(lin,F,0)
    for v in values:A.add(lin,v,0)
    quad=fullquad(values)
    for step in range(count):
        n=len(values);candidates=[]
        for _ in range(tries):
            left=rng.randrange(1,1<<n);right=rng.randrange(1,1<<n)
            if left==right:continue
            lc,rc=rng.randrange(2),rng.randrange(2)
            lv=parity(left,values)^(F if lc else 0);rv=parity(right,values)^(F if rc else 0);v=lv&rv
            if not A.reduce(lin,v)[0]:continue
            test=quad.copy()
            for w in values:A.add(test,v&w,0)
            candidates.append((len(test),-abs(v.bit_count()-64),left,right,lc,rc,v,test))
        assert candidates,'No independent bootstrap function'
        _,_,left,right,lc,rc,v,quad=max(candidates,key=lambda t:t[:2])
        features.append(dict(left=left,right=right,left_constant=lc,right_constant=rc,value=hex(v)))
        values.append(v);A.add(lin,v,0)
        print('BOOTSTRAP',step+1,'quadratic_rank',len(quad),flush=True)
    return features

def quadratic_problem(values):
    variables=list(values);n=len(variables);base={};A.add(base,F,1<<n)
    independent=[]
    for q in variables:
        rem,_=A.add(base,values[q],1<<len(independent))
        if rem:independent.append(q)
    if len(independent)!=n:return quadratic_problem({q:values[q]for q in independent})
    pairs=list(itertools.combinations(range(n),2));quad={};kernel=[]
    for k,(i,j)in enumerate(pairs):
        rem,_=A.reduce(base,values[variables[i]]&values[variables[j]])
        rem,comb=A.add(quad,rem,1<<k)
        if not rem:kernel.append(A.matrix(comb,pairs,n))
    return variables,base,pairs,quad,kernel

def decode(values,targets,seconds,work,seed):
    variables,base,pairs,quad,kernel=quadratic_problem(values);n=len(variables)
    candidates=[]
    for target,goal in targets.items():
        rem,_=A.reduce(base,goal);rem,pm=A.reduce(quad,rem)
        if rem:continue
        rows=A.matrix(pm,pairs,n);candidates.append((A.rank(rows),target,rows))
    if not candidates:raise RuntimeError(f'No quadratic target in {n} features, total span{len(base)+len(quad)}')
    candidates=sorted(candidates)[:min(8,len(candidates))]
    problem=work.with_suffix('.minrank.input');result=work.with_suffix('.minrank.result')
    if kernel and seconds:
        problem.write_text(f'{n} {len(kernel)} {len(candidates)}\n'+'\n'.join(' '.join(map(str,row))for row in kernel+[c[2]for c in candidates])+'\n')
        subprocess.run([str(ROOT/'round4_root/minrank'),str(problem),str(result),str(seconds),str(seed)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        solved=result.read_text().splitlines();nn,nt,attempts=map(int,solved[0].split());assert(nn,nt)==(n,len(candidates))
        candidates=[(int(row.split()[0]),old[1],list(map(int,row.split()[1:])))for old,row in zip(candidates,solved[1:])]
    else:attempts=0
    rank,target,rows=min(candidates,key=lambda t:(t[0],t[1]))
    assert rank==A.rank(rows)
    pm=sum(((rows[i]>>j)&1)<<k for k,(i,j)in enumerate(pairs));products,diag=A.factor(pm,pairs,n)
    value=targets[target]
    for left,right in products:value^=parity(left,[values[q]for q in variables])&parity(right,[values[q]for q in variables])
    rem,linear=A.reduce(base,value);assert not rem
    names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    cert=dict(target=target,variables=variables,products=[[names(a),names(b)]for a,b in products],
              linear=names(linear),constant=bool(linear>>n&1),toffolis=len(products),rank=rank,attempts=attempts,
              full_quadratic_rank=len(base)+len(quad))
    check=F if cert['constant'] else 0
    for q in cert['linear']:check^=values[q]
    for a,b in cert['products']:
        av=bv=0
        for q in a:av^=values[q]
        for q in b:bv^=values[q]
        check^=av&bv
    assert check==targets[target]
    return cert

def compile_lookup(table,features,seconds,work,seed,bit,certificates=None):
    pool=sorted(table);values=dict(INPUTS);owners={};active=[];done={};out=[];records=[]
    def alloc():
        q=next(q for q in pool if q not in values);out.append(f'R q{q}');return q
    for k,feature in enumerate(features):
        order=list(INPUTS)+[r['wire']for r in active]
        left=([-1]if feature['left_constant']else[])+[q for i,q in enumerate(order)if feature['left']>>i&1]
        right=([-1]if feature['right_constant']else[])+[q for i,q in enumerate(order)if feature['right']>>i&1]
        q=alloc();out+=parity_product_gates(q,left,right,[]);values[q]=int(feature['value'],16)
        active.append(dict(wire=q,left=left,right=right,value=feature['value']))
    peak=len(values);remaining=dict(table)
    def erase():
        r=active.pop();q=r['wire'];out.append(f'HMR q{q} b{bit}')
        for l in phase_parity_product(r['left'],r['right'],[]):
            out.append(l+f' if b{bit}'if l.split()[0]in('CZ','Z','NEG')else l)
        values.pop(q)
    while remaining:
        if len(values)-8==len(pool):erase()
        cert=decode(values,remaining,seconds,work,seed+len(done)) if certificates is None else dict(certificates[len(done)])
        target=cert['target'];q=alloc()
        for left,right in cert['products']:out+=parity_product_gates(q,left,right,[])
        if cert['constant']:out.append(f'X q{q}')
        out +=[f'CX q{a} q{q}'for a in cert['linear']]
        values[q]=remaining.pop(target);done[target]=q;cert['wire']=q;records.append(cert)
        peak=max(peak,len(values));print('DECODE',len(done),'target',target,'Toffoli',cert['toffolis'],'total',len(features)+sum(r['toffolis']for r in records),'features',len(values),'seeds',len(active),flush=True)
    while active:erase()
    for target in pool:
        q=done[target]
        if q==target:continue
        out.append(f'SWAP q{q} q{target}')
        for name,pos in list(done.items()):
            if pos==q:done[name]=target
            elif pos==target:done[name]=q
    assert all(k==v for k,v in done.items())
    return out,dict(bootstrap=features,decoders=records,lookup_peak_function_wires=peak,
                    toffolis=len(features)+sum(r['toffolis']for r in records),source_functions=38)

def phase_and_boundary_proof(original,start,stop,new):
    from address_probe import states_at,N
    def run(state,body,full,phases=False):
        q=list(state);events={};current={};next_event=0
        for l in body:
            p=l.split();op=p[0];w=B.qs(l)
            if op=='X':q[w[0]]^=full
            elif op=='CX':q[w[1]]^=q[w[0]]
            elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
            elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
            elif op=='R':assert q[w[0]]==0,l
            elif op=='HMR':
                if phases:
                    current[p[2]]=next_event;events[next_event]=q[w[0]];next_event+=1
                q[w[0]]=0
            elif op in ('Z','CZ','NEG'):
                if phases:
                    assert p[-2]=='if',l
                    value=full if op=='NEG'else q[w[0]]if op=='Z'else q[w[0]]&q[w[1]]
                    events[current[p[-1]]]^=value
            else:raise AssertionError(l)
        if phases:assert not any(events.values()),'Unrepaired measurement phase'
        return q,len(events)
    count=1+max(B.qs('\n'.join(original)))
    canonical=[0]*count
    for q,v in INPUTS.items():canonical[q]=v
    oldstate,oldm=run(canonical,original[start:stop],F,True)
    newstate,newm=run(canonical,new,F,True)
    assert oldstate==newstate
    actual=states_at(original,start)
    touched=set(B.qs('\n'.join(original[start:stop]+new)))
    assert all(actual[q]==0 for q in touched-set(INPUTS)),[q for q in touched-set(INPUTS)if actual[q]]
    endpoint,_=run(actual,new,(1<<N)-1)
    expected=states_at(original,stop)
    assert endpoint==expected
    bits={l.split()[2]for l in original[start:stop]if l.startswith('HMR ')}
    for bit in bits:
        use=next((l for l in original[stop:]if bit in l.split()),None)
        assert use is None or(use.startswith('HMR ')and use.split()[2]==bit),use
    return dict(status='PASS',full_domain_inputs=N,all_endpoint_wires_equal=True,
                lookup_initial_nonaddress_wires_zero=True,table_addresses=256,
                old_random_measurements=oldm,new_random_measurements=newm,
                all_measurement_phase_coefficients_zero=True,
                no_old_classical_lookup_result_read_by_suffix=True,
                domain_reduction='Both blocks touch only the eight address wires and wires initially zero. They preserve every address wire and agree on all256 address states; independent full-domain endpoint simulation also agrees.')

def transform(lines,certificate):
    """Apply a frozen network wherever the exact original lookup block occurs."""
    source=(ROOT/'round5_root/restored66_final.kmx').read_text().splitlines()
    old=source[250:7933]
    hits=[i for i in range(len(lines)-len(old)+1)if lines[i:i+8]==old[:8]and lines[i:i+len(old)]==old]
    assert len(hits)==1,hits
    start=hits[0];stop=start+len(old);table=ANF.truth(lines,start,stop)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    new,proof=compile_lookup(table,certificate['bootstrap'],0,Path('/tmp/unused_lookup_work'),0,bit,certificate['decoders'])
    proof['boundary']=phase_and_boundary_proof(lines,start,stop,new)
    return lines[:start]+new+lines[stop:],proof

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seeds',type=int,default=23);ap.add_argument('--seconds',type=float,default=1.0);ap.add_argument('--seed',type=int,default=661248);ap.add_argument('--output',type=Path,default=ROOT/'round6_memory/bootstrap23');ap.add_argument('--certificate',type=Path);a=ap.parse_args()
    source=ROOT/'round5_root/restored66_final.kmx';raw=source.read_text();lines=raw.splitlines();start,stop=250,7933
    assert lines[start]=='CCX q14 q15 q23'and lines[stop]=='X q23'
    table=ANF.truth(lines,start,stop);assert len(table)==38
    frozen=json.loads(gzip.decompress(a.certificate.read_bytes()))if a.certificate else None
    if frozen:assert frozen['source_sha256']==hashlib.sha256(raw.encode()).hexdigest()
    features=frozen['bootstrap']if frozen else bootstrap(a.seeds,a.seed)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b',raw)))
    new,proof=compile_lookup(table,features,a.seconds,a.output,a.seed,bit,None if frozen is None else frozen['decoders'])
    assert ANF.truth(new,0,len(new))==table
    proof['boundary']=phase_and_boundary_proof(lines,start,stop,new)
    out=lines[:start]+new+lines[stop:];out,allocation=B.recolor(out);text='\n'.join(out)+'\n'
    path=a.output.with_suffix('.raw.kmx.gz');path.write_bytes(gzip.compress(text.encode(),mtime=0))
    circuit=km.Circuit(text);s=circuit.operation_statistics()
    proof.update(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),source_start=start,source_stop=stop,
                 old_lookup_toffolis=248,verified_addresses=256,Q=circuit.num_qubits,static_toffolis=s.num_toffoli_like,
                 T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),output_text_sha256=hashlib.sha256(text.encode()).hexdigest())
    a.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in('bootstrap','decoders')}),flush=True)

if __name__=='__main__':main()
