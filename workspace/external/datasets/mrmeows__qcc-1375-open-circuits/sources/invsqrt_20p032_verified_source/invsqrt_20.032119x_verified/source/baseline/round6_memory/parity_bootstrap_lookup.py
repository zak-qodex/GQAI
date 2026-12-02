"""Decode an adaptive invertible coefficient-parity basis from AND features.

The rank search may add any still-undecoded output direction except its
chosen pivot. This searches a coefficient-space coset, not just one bit.
The final free CNOT matrix returns every original coefficient coordinate.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,random,re,subprocess,sys
import bootstrap_lookup as D
A,B,ROOT,F,km=D.A,D.B,D.ROOT,D.F,D.km

def mask_value(mask,values):
    result=0
    for i,v in enumerate(values):
        if mask>>i&1:result^=v
    return result

def decode(values,remaining,active,seconds,work,seed):
    variables,base,pairs,quad,kernel=D.quadratic_problem(values);n=len(variables)
    position={q:i for i,q in enumerate(variables)}
    forms=[]
    for index,row in enumerate(remaining):
        rem,_=A.reduce(base,row['value']);rem,pm=A.reduce(quad,rem)
        assert not rem,('Not quadratic',n,index)
        mat=A.matrix(pm,pairs,n);forms.append((A.rank(mat),index,mat))
    rank,pivot,initial=min(forms,key=lambda row:(row[0],row[1]))
    # These low-rank kernel representatives encode the known AND circuit:
    # g=uv, gu=g, gv=g. They are exact zero functions modulo affine terms.
    low=[]
    for feature in active:
        if any(q!=-1 and q not in position for q in feature['left']+feature['right']+[feature['wire']]):continue
        u=sum(1<<position[q]for q in feature['left']if q!=-1)
        v=sum(1<<position[q]for q in feature['right']if q!=-1)
        w=1<<position[feature['wire']]
        for x,y in ((u,v),(u,w),(v,w)):
            pm=sum((((x>>i&1)&(y>>j&1))^((x>>j&1)&(y>>i&1)))<<k for k,(i,j)in enumerate(pairs))
            low.append(A.matrix(pm,pairs,n))
    directions=[mat for _,index,mat in forms if index!=pivot]
    kernel=low+kernel+directions
    problem=work.with_suffix('.parity.input');result=work.with_suffix('.parity.result')
    problem.write_text(f'{n} {len(kernel)} 1\n'+'\n'.join(' '.join(map(str,row))for row in kernel+[initial])+'\n')
    subprocess.run([str(ROOT/'round4_root/minrank'),str(problem),str(result),str(seconds),str(seed)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    answer=result.read_text().splitlines();_,_,attempts=map(int,answer[0].split());rank,*rows=map(int,answer[1].split());assert rank==A.rank(rows)
    pm=sum(((rows[i]>>j)&1)<<k for k,(i,j)in enumerate(pairs));products,diag=A.factor(pm,pairs,n)
    product_value=0;vals=[values[q]for q in variables]
    for u,v in products:product_value^=mask_value(u,vals)&mask_value(v,vals)
    # Recover which output parity was found. Target rows are independent
    # modulo the current affine feature space; the pivot coefficient is1.
    joint={}
    for k,(value,comb)in base.items():joint[k]=(value,comb)
    for index,row in enumerate(remaining):
        rem,_=A.add(joint,row['value'],1<<(n+1+index));assert rem
    residual,encoded=A.reduce(joint,product_value);assert not residual
    output_coeff=encoded>>(n+1);assert output_coeff>>pivot&1
    goal=outmask=0
    for i,row in enumerate(remaining):
        if output_coeff>>i&1:goal^=row['value'];outmask^=row['mask']
    affine=encoded&((1<<(n+1))-1)
    names=lambda m:[q for i,q in enumerate(variables)if m>>i&1]
    cert=dict(mask=outmask,output_coeff=output_coeff,pivot=pivot,value=hex(goal),
              products=[[names(u),names(v)]for u,v in products],linear=names(affine),
              constant=bool(affine>>n&1),toffolis=len(products),rank=rank,attempts=attempts,
              variables=variables)
    actual=product_value^(F if cert['constant']else 0)
    for q in cert['linear']:actual^=values[q]
    assert actual==goal
    return cert

def finish_basis(out,completed,targets,pool,bit):
    # Move the independent completed parity rows into the original target
    # register, then invert the38x38 binary output matrix using CNOTs.
    positions=[r['wire']for r in completed]
    for i,target in enumerate(targets):
        q=positions[i]
        if q==target:continue
        out.append(f'SWAP q{q} q{target}')
        for j,pos in enumerate(positions):
            if pos==q:positions[j]=target
            elif pos==target:positions[j]=q
    matrix=[r['mask']for r in completed]
    for col in range(len(targets)):
        pivot=next(i for i in range(col,len(targets))if matrix[i]>>col&1)
        if pivot!=col:
            matrix[pivot],matrix[col]=matrix[col],matrix[pivot]
            out.append(f'SWAP q{targets[pivot]} q{targets[col]}')
        for row in range(len(targets)):
            if row!=col and matrix[row]>>col&1:
                matrix[row]^=matrix[col];out.append(f'CX q{targets[col]} q{targets[row]}')
    assert matrix==[1<<i for i in range(len(targets))]
    for q in sorted(set(pool)-set(targets)):out.append(f'HMR q{q} b{bit}')

def compile_lookup(table,features,seconds,work,seed,bit,certificates=None):
    targets=sorted(table);pool=sorted(set(targets)|{23,28,32,40})
    values=dict(D.INPUTS);active=[];out=[];done=[]
    def alloc():
        q=next(q for q in pool if q not in values);out.append(f'R q{q}');return q
    for feature in features:
        order=list(D.INPUTS)+[r['wire']for r in active]
        left=([-1]if feature['left_constant']else[])+[q for i,q in enumerate(order)if feature['left']>>i&1]
        right=([-1]if feature['right_constant']else[])+[q for i,q in enumerate(order)if feature['right']>>i&1]
        q=alloc();out+=D.parity_product_gates(q,left,right,[]);values[q]=int(feature['value'],16)
        active.append(dict(wire=q,left=left,right=right,value=feature['value']))
    remaining=[dict(mask=1<<i,value=table[q])for i,q in enumerate(targets)]
    peak=len(values)
    def erase():
        r=active.pop();q=r['wire'];out.append(f'HMR q{q} b{bit}')
        for l in D.phase_parity_product(r['left'],r['right'],[]):out.append(l+f' if b{bit}'if l.split()[0]in('CZ','Z','NEG')else l)
        values.pop(q)
    while remaining:
        if len(values)-8==len(pool):erase()
        cert=decode(values,remaining,active,seconds,work,seed+len(done))if certificates is None else dict(certificates[len(done)])
        q=alloc()
        for left,right in cert['products']:out+=D.parity_product_gates(q,left,right,[])
        if cert['constant']:out.append(f'X q{q}')
        out +=[f'CX q{a} q{q}'for a in cert['linear']]
        value=int(cert['value'],16);values[q]=value;cert['wire']=q;done.append(cert)
        pivot=cert['pivot'];comb=cert['output_coeff'];pivotrow=remaining[pivot]
        # Replace the selected pivot basis row by its chosen output parity,
        # then remove that row. Other remaining basis rows remain independent.
        remaining=[r for i,r in enumerate(remaining)if i!=pivot]
        peak=max(peak,len(values));print('PARITY_DECODE',len(done),'T',cert['toffolis'],'total',len(features)+sum(r['toffolis']for r in done),'basis',len(values),'seeds',len(active),flush=True)
    while active:erase()
    finish_basis(out,done,targets,pool,bit)
    return out,dict(bootstrap=features,decoders=done,toffolis=len(features)+sum(r['toffolis']for r in done),
                    lookup_peak_function_wires=peak,pool=pool)

def transform(lines,certificate):
    source=(ROOT/'round5_root/restored66_final.kmx').read_text().splitlines();old=source[250:7933]
    hits=[i for i in range(len(lines)-len(old)+1)if lines[i:i+8]==old[:8]and lines[i:i+len(old)]==old]
    assert len(hits)==1,hits
    start=hits[0];stop=start+len(old);table=D.ANF.truth(lines,start,stop)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    new,proof=compile_lookup(table,certificate['bootstrap'],0,Path('/tmp/unused_parity_work'),0,bit,certificate['decoders'])
    proof['boundary']=D.phase_and_boundary_proof(lines,start,stop,new)
    return lines[:start]+new+lines[stop:],proof

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--seeds',type=int,default=40);ap.add_argument('--seconds',type=float,default=1.5);ap.add_argument('--seed',type=int,default=661248);ap.add_argument('--output',type=Path,default=ROOT/'round6_memory/parity40');ap.add_argument('--certificate',type=Path);a=ap.parse_args()
    source=ROOT/'round5_root/restored66_final.kmx';raw=source.read_text();lines=raw.splitlines();start,stop=250,7933;table=D.ANF.truth(lines,start,stop)
    frozen=json.loads(gzip.decompress(a.certificate.read_bytes()))if a.certificate else None
    features=frozen['bootstrap']if frozen else D.bootstrap(a.seeds,a.seed)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b',raw)))
    new,proof=compile_lookup(table,features,a.seconds,a.output,a.seed,bit,None if frozen is None else frozen['decoders'])
    assert D.ANF.truth(new,0,len(new))==table
    proof['boundary']=D.phase_and_boundary_proof(lines,start,stop,new)
    out,allocation=B.recolor(lines[:start]+new+lines[stop:]);text='\n'.join(out)+'\n';circuit=km.Circuit(text);s=circuit.operation_statistics()
    proof.update(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),Q=circuit.num_qubits,static_toffolis=s.num_toffoli_like,
                 T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),output_text_sha256=hashlib.sha256(text.encode()).hexdigest())
    a.output.with_suffix('.raw.kmx.gz').write_bytes(gzip.compress(text.encode(),mtime=0));a.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in('bootstrap','decoders','pool')}),flush=True)

if __name__=='__main__':main()
