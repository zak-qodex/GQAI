#!/usr/bin/env python3
"""Try all three outer controls in exact borrowed-parity C3X reduction."""
from pathlib import Path
import argparse,hashlib,itertools,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round5_memory','official/kickmix','radical_norm','radical_phase']]
import dirty_parity as D
import borrow_allocator as B
import kickmix as km

def run(state,lines):
    q=state[:];full=(1<<D.N)-1
    for l in lines:
        w=B.qs(l);op=l.split()[0]
        if op=='X':q[w[0]]^=full
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
        else:raise ValueError(l)
    return q

def transform(lines):
    replacements={};records=[];active=set(range(22))
    for i,line in enumerate(lines):
        block=lines[i:i+4]
        if len(block)==4 and all(l.startswith('CCX ')and' if 'not in l for l in block):
            a,b,d=B.qs(block[0]);v=B.qs(block[1]);_,t,u=v
            if v[0]==d and block[2]==block[0]and block[3]==block[1]and len({a,b,d,t,u})==5:
                # The inherited packed-state helper does not implement native
                # SWAP. Existing candidates have only final routing SWAPs;
                # fail explicitly if a future source violates that premise.
                assert not any(l.startswith('SWAP ')for l in lines[:i]),'Native SWAP before the proof checkpoint'
                state=D.states_at(lines,i);wires=sorted(active-{u});best=None;checks=[]
                for outer in [a,b,t]:
                    left,right=[x for x in [a,b,t]if x!=outer]
                    n,affine,relations=D.parity_kernel(state,wires,outer)
                    combos=set(relations)
                    if len(relations)<=18:
                        values=[0]
                        for r in relations:values +=[x^r for x in values]
                        combos.update(values)
                    else:combos.update(x^y for x,y in itertools.combinations(relations,2))
                    checks.append(dict(outer=outer,kernel_dimension=len(relations)))
                    for value in combos:
                        pm=value>>n;parity=[q for j,q in enumerate(wires)if pm>>j&1];eligible=set(parity)-{a,b,t,u}
                        if not eligible:continue
                        corr=value&((1<<n)-1);terms=[q for j,q in enumerate(wires,1)if corr>>j&1];pivot=min(eligible)
                        prep=[f'CX q{q} q{pivot}'for q in parity if q!=pivot]
                        gates=prep+[f'CCX q{left} q{right} q{pivot}',f'CCX q{pivot} q{outer} q{u}',f'CCX q{left} q{right} q{pivot}']+list(reversed(prep))
                        if corr&1:gates.append(f'X q{u}')
                        gates +=[f'CX q{q} q{u}'for q in terms]
                        if best is None or len(gates)<len(best[0]):best=(gates,dict(outer=outer,product=[left,right],parity=parity,pivot=pivot,affine_constant=corr&1,affine_wires=terms))
                rec=dict(start=i,controls=[a,b,t],target=u,checks=checks,changed=best is not None)
                if best:
                    gates,detail=best;assert run(state,block)==run(state,gates)
                    replacements[i]=gates;rec.update(new=gates,details=detail,verified_inputs=D.N,all_wires_equal=True)
                records.append(rec);print('DIRTY_CONTROLS',rec,flush=True)
        active.update(B.qs(line))
        if line.startswith('HMR '):active.remove(B.qs(line)[0])
    out=[];i=0
    while i<len(lines):
        if i in replacements:out+=replacements[i];i+=4
        else:out.append(lines[i]);i+=1
    return out,dict(saved_static_toffolis=len(replacements),checks=records)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    source=a.input.read_text();L,r=transform(source.splitlines());a.output.with_suffix('.kmx').write_text('\n'.join(L)+'\n')
    c=km.Circuit('\n'.join(L)+'\n');c.to_file(a.output.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    r.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(source.encode()).hexdigest(),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k!='checks'},flush=True)
if __name__=='__main__':main()
