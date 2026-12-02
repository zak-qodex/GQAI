#!/usr/bin/env python3
"""Exact coefficient-parity lookup with a configurable bounded wire pool."""
from pathlib import Path
import argparse,gzip,hashlib,json,re
import parity_bootstrap_lookup as P
import subspace_bootstrap_lookup as S
D,A,B,ROOT,F,km=P.D,P.A,P.B,P.ROOT,P.F,P.km

def compile_lookup(table,features,pool,seconds,work,seed,bit,certificates=None,warm_first=False):
    targets=sorted(table);pool=sorted(pool)
    assert set(targets)<=set(pool)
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
        row=active.pop();q=row['wire'];out.append(f'HMR q{q} b{bit}')
        for line in D.phase_parity_product(row['left'],row['right'],[]):
            out.append(line+f' if b{bit}'if line.split()[0]in('CZ','Z','NEG')else line)
        values.pop(q)
    while remaining:
        if len(values)-8==len(pool):erase()
        if certificates is not None:cert=dict(certificates[len(done)])
        elif warm_first and not done:
            from dynamic_frontier_probe import states
            old=json.loads(gzip.decompress((ROOT/'round6_memory/subspace35_refined.proof.json.gz').read_bytes()))
            _,oldvalues,_,_,_=next(states(old));oldcert=old['decoders'][0]
            byvalue={v:q for q,v in values.items()};mapping={q:byvalue[v]for q,v in oldvalues.items()}
            output_basis={}
            for i,row in enumerate(remaining):A.add(output_basis,row['value'],1<<i)
            residual,coefficient=A.reduce(output_basis,int(oldcert['value'],16));assert not residual and coefficient
            cert=dict(oldcert,products=[[[mapping[q]for q in side]for side in product]for product in oldcert['products']],
                      linear=[mapping[q]for q in oldcert['linear']],variables=[mapping[q]for q in oldcert['variables']],
                      mask=coefficient,output_coeff=coefficient,pivot=(coefficient&-coefficient).bit_length()-1)
        else:cert=S.decode(values,remaining,active,seconds,work,seed+len(done))
        q=alloc()
        for left,right in cert['products']:out+=D.parity_product_gates(q,left,right,[])
        if cert['constant']:out.append(f'X q{q}')
        out +=[f'CX q{a} q{q}'for a in cert['linear']]
        value=int(cert['value'],16);values[q]=value;cert['wire']=q;done.append(cert)
        remaining=[r for i,r in enumerate(remaining)if i!=cert['pivot']]
        peak=max(peak,len(values));print('POOL_DECODE',len(done),'T',cert['toffolis'],'total',len(features)+sum(r['toffolis']for r in done),'basis',len(values),'seeds',len(active),flush=True)
    while active:erase()
    P.finish_basis(out,done,targets,pool,bit)
    return out,dict(bootstrap=features,decoders=done,toffolis=len(features)+sum(r['toffolis']for r in done),lookup_peak_function_wires=peak,pool=pool)

def transform(lines,certificate):
    old=certificate['original_block'];hits=[i for i in range(len(lines)-len(old)+1)if lines[i:i+8]==old[:8]and lines[i:i+len(old)]==old]
    assert len(hits)==1,hits
    start=hits[0];stop=start+len(old);table=D.ANF.truth(lines,start,stop)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    new,proof=compile_lookup(table,certificate['bootstrap'],certificate['pool'],0,Path('/tmp/unused_pool_lookup'),0,bit,certificate['decoders'])
    proof['boundary']=D.phase_and_boundary_proof(lines,start,stop,new)
    return lines[:start]+new+lines[stop:],proof

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,default=ROOT/'round5_root/restored66_final.kmx');ap.add_argument('--start',type=int,default=250);ap.add_argument('--stop',type=int,default=7933)
    ap.add_argument('--seeds',type=int,default=35);ap.add_argument('--pool',type=int,default=41);ap.add_argument('--seconds',type=float,default=1.0);ap.add_argument('--seed',type=int,default=771834);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--certificate',type=Path);ap.add_argument('--warm-first',action='store_true');a=ap.parse_args()
    raw=a.source.read_text();lines=raw.splitlines();table=D.ANF.truth(lines,a.start,a.stop)
    frozen=json.loads(gzip.decompress(a.certificate.read_bytes()))if a.certificate else None
    initial=json.loads(gzip.decompress((ROOT/'round6_memory/subspace35_refined.proof.json.gz').read_bytes()))
    features=frozen['bootstrap']if frozen else initial['bootstrap'][:a.seeds]
    touched=set(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines[a.start:a.stop]))))
    extras=sorted(touched-set(range(22))-set(table))
    pool=frozen['pool']if frozen else sorted(set(table)|set(extras[:a.pool-len(table)]))
    assert len(pool)==a.pool,(len(pool),a.pool,sorted(table),extras)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b',raw)))
    new,proof=compile_lookup(table,features,pool,a.seconds,a.output,a.seed,bit,None if frozen is None else frozen['decoders'],a.warm_first)
    assert D.ANF.truth(new,0,len(new))==table
    proof['boundary']=D.phase_and_boundary_proof(lines,a.start,a.stop,new)
    out,allocation=B.recolor(lines[:a.start]+new+lines[a.stop:]);text='\n'.join(out)+'\n';circuit=km.Circuit(text);stats=circuit.operation_statistics()
    proof.update(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),output_text_sha256=hashlib.sha256(text.encode()).hexdigest(),original_block=lines[a.start:a.stop],old_lookup_toffolis=sum(s.startswith('CCX ')for s in lines[a.start:a.stop]),start=a.start,stop=a.stop)
    a.output.with_suffix('.raw.kmx.gz').write_bytes(gzip.compress(text.encode(),mtime=0));a.output.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    for suffix in ('.products.input','.products.result'):
        p=a.output.with_suffix(suffix)
        if p.exists():p.unlink()
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in('bootstrap','decoders','pool','original_block')}),flush=True)

if __name__=='__main__':main()
