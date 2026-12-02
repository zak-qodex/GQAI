#!/usr/bin/env python3
"""Move an existing diagonal repair together with its following random HMR.

The pass uses syntactic commutation on complete top-level condition scopes.
Every crossed operation has disjoint quantum operands, and no classical
write/read dependence is crossed. It changes no operation or measurement,
so its proof applies to every input state and every measurement history.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, re, sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'official/kickmix')]
import borrow_allocator as B
import kickmix as km
BRE=re.compile(r'\bb(\d+)\b')
DIAGONAL={'NEG','Z','CZ','CCZ','Z_POW','PUSH_CONDITION','POP_CONDITION'}
METADATA={'REGISTER','APPEND_TO_REGISTER','INFO_TAG'}


def atoms(lines):
    result=[]; start=0; depth=0
    for i,line in enumerate(lines):
        if line.startswith('PUSH_CONDITION'):depth+=1
        elif line.startswith('POP_CONDITION'):depth-=1
        assert depth>=0
        if depth==0:
            result.append((i if start==i else start,lines[start:i+1]))
            start=i+1
    assert depth==0 and start==len(lines)
    return result


def accesses(block):
    quantum=set();reads=set();writes=set();barrier=False
    for line in block:
        p=line.split();op=p[0]
        quantum.update(B.qs(line))
        bits=list(map(int,BRE.findall(line)))
        if op in METADATA:barrier=True
        elif op in {'HMR','BIT_STORE0','BIT_STORE1'}:
            assert bits
            writes.add(bits[0]);reads.update(bits[1:])
        elif op=='BIT_INVERT':
            assert bits
            writes.add(bits[0]);reads.update(bits)
        else:reads.update(bits)
    return quantum,reads,writes,barrier


def independent(a,b):
    aq,ar,aw,ab=accesses(a);bq,br,bw,bb=accesses(b)
    return not(ab or bb or aq&bq or aw&(br|bw) or bw&(ar|aw))


def transform(lines):
    blocks=atoms(lines);records=[];i=1
    while i<len(blocks):
        old,block=blocks[i]
        if len(block)!=1 or not block[0].startswith('HMR ') or ' if 'in block[0]:
            i+=1;continue
        first=i
        while first>0 and all(s.split()[0]in DIAGONAL for s in blocks[first-1][1]):
            first-=1
        if first==i:
            i+=1;continue
        group=blocks[first:i+1]
        combined=[s for _,ls in group for s in ls]
        new=first
        while new>0 and independent(combined,blocks[new-1][1]):new-=1
        if new<first:
            crossed=[s for _,ls in blocks[new:first]for s in ls]
            assert independent(combined,crossed)
            records.append(dict(original_first=group[0][0],original_hmr=old,
                earlier_boundary=blocks[new][0],moved_operations=len(combined),
                crossed_operations=len(crossed),measurement=block[0],
                quantum_support=sorted(accesses(combined)[0]),
                classical_reads=sorted(accesses(combined)[1]),
                classical_writes=sorted(accesses(combined)[2]),
                crossed_sha256=hashlib.sha256(('\n'.join(crossed)+'\n').encode()).hexdigest()))
            blocks[new:i+1]=group+blocks[new:first]
        i+=1
    out=[s for _,ls in blocks for s in ls]
    assert sorted(out)==sorted(lines)
    return out,dict(changed=len(records),moves=records,
        old_peak=max(B.live_count(lines)),new_peak=max(B.live_count(out)),
        proof='Exact disjoint-operand commutation; no crossed classical write/read dependency; complete condition scopes; identical operation multiset.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();raw=a.input.read_bytes()
    source=gzip.decompress(raw).decode()if a.input.suffix=='.gz'else raw.decode()
    out,proof=transform(source.splitlines())
    out,allocation=B.recolor(out)
    text='\n'.join(out)+'\n';a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.with_suffix('.kmx').write_text(text)
    circuit=km.Circuit(text);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb')
    stats=circuit.operation_statistics()
    proof.update(source_sha256=hashlib.sha256(source.encode()).hexdigest(),
        circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
        Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,
        fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4))
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps({k:v for k,v in proof.items()if k!='moves'},indent=2),flush=True)

if __name__=='__main__':main()
