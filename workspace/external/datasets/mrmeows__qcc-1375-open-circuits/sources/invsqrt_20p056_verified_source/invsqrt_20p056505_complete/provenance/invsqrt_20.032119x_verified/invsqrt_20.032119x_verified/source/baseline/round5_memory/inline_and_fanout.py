"""Inline a clean AND fanout into an existing dirty output pivot.

R t; CCX(a,b,t); CX(t,u_i)...; HMR(t,m); CZ(a,b) if m
is exactly one multi-target Toffoli. Conjugate CCX(a,b,u_0) by CNOTs from
u_0 to the other outputs to implement it with one Toffoli and no t wire.
Every output may be dirty. The removed random outcome must be unused later.
"""
from pathlib import Path
import argparse,gzip,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B

def transform(lines):
    out=[];records=[];i=0
    while i<len(lines):
        if not lines[i].startswith('R ')or i+1>=len(lines)or not lines[i+1].startswith('CCX ')or' if 'in lines[i+1]:out.append(lines[i]);i+=1;continue
        t=B.qs(lines[i])[0];a,b,c=B.qs(lines[i+1])
        if c!=t:out.append(lines[i]);i+=1;continue
        j=i+2;targets=[]
        while j<len(lines)and lines[j].startswith(f'CX q{t} ')and' if 'not in lines[j]:targets.append(B.qs(lines[j])[1]);j+=1
        if not targets or j+1>=len(lines)or not lines[j].startswith(f'HMR q{t} '):out.append(lines[i]);i+=1;continue
        bit=lines[j].split()[2]
        if lines[j+1].split()[0]!='CZ'or set(B.qs(lines[j+1]))!={a,b}or not lines[j+1].endswith(f' if {bit}'):out.append(lines[i]);i+=1;continue
        if {a,b,t}&set(targets):out.append(lines[i]);i+=1;continue
        safe=True
        for later in lines[j+2:]:
            p=later.split()
            if bit not in p:continue
            safe=(p[0]=='HMR'and p[2]==bit)or(p[0]in['BIT_STORE0','BIT_STORE1']and p[1]==bit);break
        if not safe:out.append(lines[i]);i+=1;continue
        parity=set()
        for q in targets:parity.symmetric_difference_update({q})
        targets=sorted(parity)
        if targets:
            pivot=targets[0];fan=[f'CX q{pivot} q{q}'for q in targets[1:]]
            replacement=fan+[f'CCX q{a} q{b} q{pivot}']+fan
        else:replacement=[];pivot=None
        # Arbitrary dirty pivot and any other target: CNOT conjugation adds
        # a*b to both while canceling the pivot's prior value. The local
        # measurement contributes m*a*b and its old CZ repair cancels it.
        for av,bv,pv,uv,m in itertools.product((0,1),repeat=5):
            f=av&bv;u=uv^pv;p=pv^f;u^=p
            assert p==pv^f and u==uv^f and ((m&f)^(m&av&bv))==0
        records.append(dict(start=i,stop=j+2,temporary=t,controls=[a,b],targets=targets,pivot=pivot,
                            old_toffolis=1,new_toffolis=int(bool(targets)),removed_measurement=bit,
                            arbitrary_dirty_output_identity=True,measurement_phase_identity=True,new=replacement))
        out+=replacement;i=j+2
    return out,dict(rewrites=len(records),saved_static_toffolis=sum(r['old_toffolis']-r['new_toffolis']for r in records),identities=records)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args();src=Path(a.input)
    raw=gzip.decompress(src.read_bytes()).decode()if src.suffix=='.gz'else src.read_text()
    lines,proof=transform(raw.splitlines());lines,allocation=B.recolor(lines);text='\n'.join(lines)+'\n';p=Path(a.output)
    p.write_bytes(gzip.compress(text.encode(),mtime=0));proof.update(Q=allocation['Q'],peak_live=allocation['peak_live'],source_sha256=hashlib.sha256(raw.encode()).hexdigest(),output_text_sha256=hashlib.sha256(text.encode()).hexdigest())
    report=p.with_suffix('.proof.json.gz');report.write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print({k:v for k,v in proof.items()if k!='identities'},flush=True)
