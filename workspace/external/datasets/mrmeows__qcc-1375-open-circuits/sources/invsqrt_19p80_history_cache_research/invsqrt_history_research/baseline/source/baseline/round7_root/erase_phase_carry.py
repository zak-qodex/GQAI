#!/usr/bin/env python3
"""Replace a temporary carry used only for a phase and a target XOR.

g=c XOR (a AND b) need not occupy a clean qubit. The target update uses
CX(c,t),CCX(a,b,t), and its measurement-controlled phase uses CZ(c,t),
CCZ(a,b,t). The old temporary's independent HMR phase cancels its CZ repair.
The trade is one extra conditional CCZ (half a mean Toffoli for a random
predicate), certified by an exhaustive local truth table for both outcomes.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'round6_root'),str(ROOT/'official/kickmix')]
import borrow_allocator as B
import phase_cone as P
import kickmix as km


def identify(lines,i):
    old=lines[i:i+9]
    if len(old)!=9:return None
    z=[s.split()for s in old]
    if [p[0]for p in z]!=['R','CCX','CX','Z','CZ','CX','CX','HMR','CZ']:return None
    if [len(p)for p in z]!=[2,4,3,4,5,3,3,3,5]:return None
    g=z[0][1];a,b,target=z[1][1:];c,cg=z[2][1:]
    if target!=g or cg!=g:return None
    d,m=z[3][1],z[3][3]
    if z[3][2]!='if'or z[4][-2:]!=['if',m]or g not in z[4][1:3]:return None
    t=next(q for q in z[4][1:3]if q!=g)
    if len({g,a,b,c,t})!=5:return None
    mr=z[7][2]
    if z[5]!=['CX',g,t]or z[6]!=['CX',c,g]or z[7][1]!=g:return None
    if z[8]!=['CZ',a,b,'if',mr]or m==mr:return None
    if not P.next_write_before_read(lines,i+9,mr[1:]):return None
    new=[old[3],f'CZ {c} {t} if {m}',f'CCZ {a} {b} {t} if {m}',f'CX {c} {t}',f'CCX {a} {b} {t}']
    return new,dict(a=a,b=b,c=c,d=d,t=t,g=g,predicate=m,removed_outcome=mr)


def certify(old,new,v):
    wires=sorted(set(q for s in old+new for q in re.findall(r'\bq\d+\b',s)))
    data=[q for q in wires if q!=v['g']]
    def execute(lines,initial,m,k):
        state=initial.copy();phase=0;bits={v['predicate']:m,v['removed_outcome']:k}
        for line in lines:
            p=line.split();op=p[0];qs=re.findall(r'\bq\d+\b',line)
            enabled=bits[p[-1]]if' if 'in line else 1
            if not enabled:continue
            if op=='R':assert state[qs[0]]==0
            elif op=='CX':state[qs[1]]^=state[qs[0]]
            elif op=='CCX':state[qs[2]]^=state[qs[0]]&state[qs[1]]
            elif op in {'Z','CZ','CCZ'}:
                value=1
                for q in qs:value&=state[q]
                phase^=value
            elif op=='HMR':phase^=bits[p[-1]]&state[qs[0]];state[qs[0]]=0
            else:raise AssertionError(line)
        return state,phase
    tested=0
    for values in itertools.product((0,1),repeat=len(data)):
        initial=dict(zip(data,values));initial[v['g']]=0
        for m,k in itertools.product((0,1),repeat=2):
            assert execute(old,initial,m,k)==execute(new,initial,m,k)
            tested+=1
    return tested


def transform(lines,cap):
    counts=B.live_count(lines);out=[];records=[];i=0;depth=0
    while i<len(lines):
        match=identify(lines,i)if depth==0 and max(counts[i:i+9],default=0)>cap else None
        if match:
            new,variables=match
            tested=certify(lines[i:i+9],new,variables)
            records.append(dict(first=i,stop=i+9,variables=variables,local_basis_and_measurement_assignments=tested,old=lines[i:i+9],new=new))
            out+=new;i+=9;continue
        line=lines[i];out.append(line)
        if line.startswith('PUSH_CONDITION'):depth+=1
        elif line.startswith('POP_CONDITION'):depth-=1
        i+=1
    assert not depth
    return out,dict(changed=len(records),records=records,proof='Universal local basis and phase equality for every data assignment and both independent random outcomes; removed classical outcome overwritten before any later read.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('--cap',type=int,default=64)
    a=p.parse_args();source=a.input.read_text();out,proof=transform(source.splitlines(),a.cap)
    out,allocation=B.recolor(out);text='\n'.join(out)+'\n'
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=c.operation_statistics()
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(source.encode()).hexdigest(),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps({k:v for k,v in proof.items()if k!='records'},indent=2),flush=True)

if __name__=='__main__':main()
