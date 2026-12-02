#!/usr/bin/env python3
"""Push a temporary AND XOR through its Clifford reads, then cancel it.

For C=CCX(a,b,r), C Z(r) C=Z(r) CZ(a,b),
C CZ(r,t) C=CZ(r,t) CCZ(a,b,t), and
C CX(r,t) C=CX(r,t) CCX(a,b,t). The controls stay unchanged.
Complete classical condition scopes and disjoint measurements are preserved.
Each accepted rewrite strictly lowers the modeled mean Toffoli count.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'official/kickmix')]
import borrow_allocator as B
import kickmix as km


def written(line):
    p=line.split();q=B.qs(line);op=p[0]
    if op in {'X','R','HMR'}:return set(q)
    if op in {'CX','CCX'}:return {q[-1]}
    if op=='SWAP':return set(q)
    if op=='CSWAP':return set(q[1:])
    return set()


def scopes(lines):
    stack=[];contexts=[]
    for i,line in enumerate(lines):
        contexts.append(tuple(stack))
        if line.startswith('PUSH_CONDITION'):stack.append(i)
        elif line.startswith('POP_CONDITION'):stack.pop()
    assert not stack
    return contexts


def candidate(lines,i,contexts,max_window):
    line=lines[i];p=line.split()
    if p[0]!='CCX'or' if 'in line:return None
    a,b,r=B.qs(line);control={a,b};base=contexts[i];new=[];reads=[];added=0.0
    for j in range(i+1,min(len(lines),i+max_window)):
        s=lines[j];op=s.split()[0];q=B.qs(s)
        if contexts[j][:len(base)]!=base:return None
        if op=='CCX'and' if 'not in s and contexts[j]==base and q[-1]==r and set(q[:2])==control:
            old_cost=2.0*2**(-len(base))
            if not reads or added>=old_cost-1e-12:return None
            return j,new,dict(first=i,stop=j+1,controls=[a,b],target=r,reads=reads,
                original_expected_toffolis=old_cost,new_expected_toffolis=added,
                expected_mean_saving=old_cost-added,condition_depth=len(base),
                proof='Exact Toffoli conjugation identities; unchanged controls; paired gates in the same classical scope; no other use or write of the product target.')
        if written(s)&(control|{r}):return None
        extra=None
        if r in q:
            suffix=' if '+s.split(' if ')[1]if' if 'in s else''
            if op=='Z'and q==[r]:extra=f'CZ q{a} q{b}'+suffix
            elif op=='CZ'and len(q)==2:
                t=next(w for w in q if w!=r)
                if t in control:return None
                extra=f'CCZ q{a} q{b} q{t}'+suffix
            elif op=='CX'and q[0]==r:
                t=q[1]
                if t in control:return None
                extra=f'CCX q{a} q{b} q{t}'+suffix
            else:return None
            if extra.split()[0]in {'CCX','CCZ'}:
                added+=2**(-len(contexts[j])-int(' if 'in s))
            reads.append(dict(line=j,old=s,extra=extra))
        new.append(s)
        if extra:new.append(extra)
    return None


def transform(lines,max_window=2048):
    records=[]
    for pass_no in range(20):
        contexts=scopes(lines);out=[];i=0;changed=0
        while i<len(lines):
            hit=candidate(lines,i,contexts,max_window)
            if hit:
                end,new,rec=hit;rec['pass']=pass_no
                rec['old_segment_sha256']=hashlib.sha256(('\n'.join(lines[i:end+1])+'\n').encode()).hexdigest()
                records.append(rec);out+=new;i=end+1;changed+=1
            else:out.append(lines[i]);i+=1
        lines=out
        if not changed:break
    return lines,dict(changed=len(records),records=records,
        expected_mean_saving=sum(r['expected_mean_saving']for r in records),
        proof_scope='Universal operator identities, independent of legal-domain arithmetic; random measurement predicates retain their existing scopes.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--max-window',type=int,default=2048)
    a=p.parse_args();source=a.input.read_text();out,proof=transform(source.splitlines(),a.max_window)
    out,allocation=B.recolor(out);text='\n'.join(out)+'\n'
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=c.operation_statistics()
    proof.update(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(source.encode()).hexdigest(),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps({k:v for k,v in proof.items()if k!='records'},indent=2),flush=True)

if __name__=='__main__':main()
