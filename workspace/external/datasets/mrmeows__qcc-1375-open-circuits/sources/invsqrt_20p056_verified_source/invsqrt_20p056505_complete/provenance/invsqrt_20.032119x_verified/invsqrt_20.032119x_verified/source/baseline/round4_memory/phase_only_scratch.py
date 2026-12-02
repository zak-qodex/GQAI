"""Eliminate a clean product ancilla used only for Z/CZ phase repairs.

For t=a*b XOR an affine term, substitute t directly into every diagonal
phase. Quadratic phases become Clifford; cubic phases sharing a*b use one
CCZ on the parity of their third controls. The HMR/CZ cleanup pair contributes
zero net phase and can be removed when its outcome has no further readers.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B

def condition(line):return line[line.index(' if '):] if ' if ' in line else ''

def verify_emitted_phase(lines,expected):
    """Check the actual Clifford/CCZ emission over arbitrary Boolean wires."""
    n=1+max((q for line in lines for q in B.qs(line)),default=0)
    q=[{1<<i} for i in range(n)];initial=[set(v) for v in q];groups={}
    for line in lines:
        op=line.split()[0];w=B.qs(line)
        if op=='CX':q[w[1]]^=q[w[0]];continue
        poly={0}
        if op!='NEG':
            for wire in w:
                product=set()
                for a in poly:
                    for b in q[wire]:product^={a|b}
                poly=product
        assert op in ['Z','CZ','CCZ','NEG']
        groups.setdefault(condition(line),set()).symmetric_difference_update(poly)
    assert q==initial
    assert {c:v for c,v in groups.items() if v}=={c:v for c,v in expected.items() if v}

def transform(lines):
    out=[];records=[];i=0
    while i<len(lines):
        first=i
        if not lines[i].startswith('R ') or i+1>=len(lines) or not lines[i+1].startswith('CCX '):out.append(lines[i]);i+=1;continue
        target=B.qs(lines[i])[0];a,b,t=B.qs(lines[i+1])
        if t!=target or condition(lines[i+1]):out.append(lines[i]);i+=1;continue
        j=i+2;affine=set();prefix=[]
        while j<len(lines):
            op=lines[j].split()[0];w=B.qs(lines[j])
            if condition(lines[j]) or not((op=='CX' and w[-1]==t) or(op=='X' and w==[t])):break
            affine^={0 if op=='X' else 1<<w[0]};prefix.append(lines[j]);j+=1
        mid=[]
        while j<len(lines) and lines[j].split()[0] in ['Z','CZ','NEG']:
            mid.append(lines[j]);j+=1
        if not mid or lines[j:j+len(prefix)]!=list(reversed(prefix)):out.append(lines[i]);i+=1;continue
        j+=len(prefix)
        if j>=len(lines) or not lines[j].startswith(f'HMR q{t} '):out.append(lines[i]);i+=1;continue
        bit=lines[j].split()[-1];j+=1
        if j>=len(lines) or lines[j].split()[0]!='CZ' or set(B.qs(lines[j]))!={a,b} or condition(lines[j])!=f' if {bit}':out.append(lines[i]);i+=1;continue
        stop=j+1
        # A reused classical bit may be overwritten later, but its erased
        # measurement value must not be read outside the removed local repair.
        safe=True
        for later in lines[stop:]:
            if not re.search(r'\b'+bit+r'\b',later):continue
            safe=later.startswith('HMR ') and later.split()[-1]==bit
            break
        if not safe:out.append(lines[i]);i+=1;continue
        product=(1<<a)|(1<<b);function={product}^affine;groups={}
        for line in mid:
            op=line.split()[0];w=B.qs(line);cond=condition(line)
            if op=='NEG':poly={0}
            elif op=='Z':poly=function if w[0]==t else {1<<w[0]}
            else:
                left=function if w[0]==t else {1<<w[0]};right=function if w[1]==t else {1<<w[1]};poly=set()
                for x in left:
                    for y in right:poly^={x|y}
            groups.setdefault(cond,set()).symmetric_difference_update(poly)
        replacement=[];cost=0
        for cond,poly in sorted(groups.items()):
            thirds=[]
            for term in sorted(poly):
                wires=[q for q in range(1+max(a,b,t,term.bit_length())) if term>>q&1]
                if len(wires)<=2:
                    op=['NEG','Z','CZ'][len(wires)];replacement.append(op+(' '+' '.join(f'q{q}' for q in wires) if wires else '')+cond)
                else:
                    assert len(wires)==3 and a in wires and b in wires,(first,line,wires)
                    thirds.append(next(q for q in wires if q not in [a,b]))
            if thirds:
                pivot=min(thirds);prep=[f'CX q{q} q{pivot}' for q in sorted(thirds) if q!=pivot]
                replacement+=prep+[f'CCZ q{a} q{b} q{pivot}'+cond]+list(reversed(prep));cost+=1
        if cost>1:out.append(lines[i]);i+=1;continue
        verify_emitted_phase(replacement,groups)
        records.append(dict(start=first,stop=stop,target=t,controls=[a,b],affine=sorted(affine),old_toffolis=1,new_toffolis=cost,
                            old_ops=stop-first,new_ops=len(replacement),measurement=bit,conditional_scope='preserved'))
        out+=replacement;i=stop
    return out,records

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
    out,records=transform(Path(args.input).read_text().splitlines());p=Path(args.output);p.write_text('\n'.join(out)+'\n')
    p.with_suffix('.phase_scratch.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(dict(rewrites=len(records),saved_static_toffolis=sum(1-r['new_toffolis'] for r in records),records=records),indent=2))
