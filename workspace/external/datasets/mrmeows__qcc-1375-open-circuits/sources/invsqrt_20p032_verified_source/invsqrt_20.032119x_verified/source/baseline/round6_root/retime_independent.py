#!/usr/bin/env python3
"""Advance unconditional HMR across operations on disjoint operands.

This is a syntactic commutation proof for every quantum input.  A moved HMR
crosses no use of its qubit or classical result and crosses only complete
classical condition scopes.  No measurement or correction is added.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'official/kickmix')]
import borrow_allocator as B
import kickmix as km
BRE=re.compile(r'\bb(\d+)\b')


def transform(lines):
    depth=0;before=[]
    for line in lines:
        before.append(depth)
        if line.startswith('PUSH_CONDITION'):depth+=1
        elif line.startswith('POP_CONDITION'):depth-=1
    before.append(depth);assert depth==0
    first=next(i for i,line in enumerate(lines)if not line.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')))
    lq={};lb={};moves=[]
    for i,line in enumerate(lines):
        w=B.qs(line);bits=list(map(int,BRE.findall(line)))
        if line.startswith('HMR ')and before[i]==0:
            q,b=w[0],bits[0]
            earliest=max(lq.get(q,-1),lb.get(b,-1),first-1)+1
            while before[earliest]!=0:earliest+=1
            if earliest<i:
                assert all(q not in B.qs(g)and b not in map(int,BRE.findall(g))for g in lines[earliest:i])
                moves.append(dict(old=i,new=earliest,line=line,qubit=q,bit=b))
        for q in w:lq[q]=i
        for b in bits:lb[b]=i
    ins={};removed={m['old']for m in moves}
    for m in moves:ins.setdefault(m['new'],[]).append(m['line'])
    out=[]
    for i,line in enumerate(lines):
        out+=ins.get(i,[])
        if i not in removed:out.append(line)
    report=dict(changed=len(moves),moves=moves,
                old_peak=max(B.live_count(lines)),new_peak=max(B.live_count(out)),
                proof='Disjoint quantum operands, disjoint classical result, complete condition scopes')
    return out,report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();raw=a.input.read_text();out,proof=transform(raw.splitlines())
    out,alloc=B.recolor(out);text='\n'.join(out)+'\n'
    a.output.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=c.operation_statistics()
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,
                 source_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                 circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print(json.dumps({k:v for k,v in proof.items()if k!='moves'},indent=2),flush=True)


if __name__=='__main__':main()
