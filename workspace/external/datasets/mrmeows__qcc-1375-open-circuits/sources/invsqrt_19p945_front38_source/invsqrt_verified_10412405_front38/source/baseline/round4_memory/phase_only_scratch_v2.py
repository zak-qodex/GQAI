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

def classical_contexts(lines):
    bits={};scope=[];result={};fresh=1
    for i,line in enumerate(lines):
        op=line.split()[0];bs=list(map(int,re.findall(r'\bb(\d+)\b',line)))
        if op=='R' and i+1<len(lines) and lines[i+1].startswith('CCX '):result[i]=(bits.copy(),scope.copy())
        if op=='HMR':bits[bs[0]]=None if scope or condition(line) else 1<<fresh;fresh+=1
        elif op=='PUSH_CONDITION':scope.append(bits.get(bs[0],0))
        elif op=='POP_CONDITION':scope.pop()
        elif op=='BIT_INVERT':
            old=bits.get(bs[0],0);other=bits.get(bs[1],0) if len(bs)>1 else 1
            bits[bs[0]]=None if scope or old is None or other is None else old^other
    assert not scope
    return result

def parity_weight(terms,context):
    bits,scope=context;expression=0
    for bit in terms:
        value=1 if bit is None else bits.get(bit,0)
        if value is None:return None
        expression^=value
    if expression in (0,1):return float(expression)
    if any(v is None for v in scope):return None
    basis={}
    for v in scope:
        row=v^1
        while row&~1:
            pivot=row.bit_length()-1
            if pivot in basis:row^=basis[pivot]
            else:basis[pivot]=row;break
        else:
            if row==1:return 0.0
    while expression&~1:
        pivot=expression.bit_length()-1
        if pivot not in basis:return 0.5
        expression^=basis[pivot]
    return float(expression)

def matrix_rank(rows):
    basis={}
    for row in rows:
        while row:
            pivot=row.bit_length()-1
            if pivot in basis:row^=basis[pivot]
            else:basis[pivot]=row;break
    return len(basis)

def inverse_rows(rows):
    a=list(rows);n=len(a);b=[1<<i for i in range(n)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k]>>j&1);a[j],a[k]=a[k],a[j];b[j],b[k]=b[k],b[j]
        for k in range(n):
            if k!=j and a[k]>>j&1:a[k]^=a[j];b[k]^=b[j]
    return b

def joint_emit(groups,a,b,context):
    clifford=[];labels=[];rows=[]
    for cond,poly in sorted(groups.items()):
        third=0
        for term in sorted(poly):
            wires=[q for q in range(term.bit_length()) if term>>q&1]
            if len(wires)<=2:
                op=['NEG','Z','CZ'][len(wires)];clifford.append(op+(' '+' '.join(f'q{q}' for q in wires) if wires else '')+cond)
            else:
                assert len(wires)==3 and a in wires and b in wires
                third^=1<<next(q for q in wires if q not in [a,b])
        if third:labels.append(None if not cond else int(re.findall(r'\bb(\d+)\b',cond)[0]));rows.append(third)
    basis={};quantum=[];coordinates=[]
    for value in rows:
        v=value;comb=0
        while v:
            pivot=v.bit_length()-1
            if pivot in basis:v^=basis[pivot][0];comb^=basis[pivot][1]
            else:
                j=len(quantum);quantum.append(value);basis[pivot]=(v,comb^(1<<j));comb=1<<j;break
        coordinates.append(comb)
    rank=len(quantum)
    classical=[sum(((c>>j)&1)<<k for k,c in enumerate(coordinates)) for j in range(rank)]
    def combination(mask,values):
        result=0
        for j,value in enumerate(values):
            if mask>>j&1:result^=value
        return result
    def terms(value):return [label for j,label in enumerate(labels) if value>>j&1]
    candidates=[]
    for mask in range(1,1<<rank):
        c=combination(mask,classical);w=parity_weight(terms(c),context)
        candidates.append((1.0 if w is None else w,c.bit_count(),mask,c))
    chosen=[]
    for weight,_,mask,c in sorted(candidates):
        if matrix_rank(chosen+[mask])>len(chosen):chosen.append(mask)
        if len(chosen)==rank:break
    if rank==2:
        options=[]
        for u in (1,2,3):
            for v in (1,2,3):
                if u==v:continue
                cs=[combination(m,classical) for m in [u,v]]
                ws=[parity_weight(terms(c),context) for c in cs]
                cost=sum(1.0 if w is None else w for w in ws)
                if parity_weight(terms(cs[0]^cs[1]),context)==1.0:cost=1.0
                options.append((cost,sum(c.bit_count() for c in cs),u,v))
        _,_,u,v=min(options);chosen=[u,v]
    inv=inverse_rows(chosen) if rank else []
    transformed_c=[combination(mask,classical) for mask in chosen]
    transformed_q=[combination(sum(((inv[j]>>i)&1)<<j for j in range(rank)),quantum) for i in range(rank)]
    weights=[parity_weight(terms(c),context) for c in transformed_c]
    cost=sum(1.0 if w is None else w for w in weights)
    if rank==2 and parity_weight(terms(transformed_c[0]^transformed_c[1]),context)==1.0:cost=1.0
    out=clifford[:];certificate=[]
    for c,q,w in zip(transformed_c,transformed_q,weights):
        ct=terms(c);thirds=[j for j in range(q.bit_length()) if q>>j&1];pivot=min(thirds)
        qp=[f'CX q{j} q{pivot}' for j in thirds if j!=pivot]
        measured=sorted(bit for bit in ct if bit is not None)
        if measured:
            cb=measured[0];cp=[f'BIT_INVERT b{cb} if b{bit}' for bit in measured[1:]]
            if None in ct:cp.append(f'BIT_INVERT b{cb}')
            cond=f' if b{cb}'
        else:assert ct==[None];cp=[];cond=''
        out+=cp+qp+[f'CCZ q{a} q{b} q{pivot}'+cond]+list(reversed(qp))+list(reversed(cp))
        certificate.append(dict(classical_parity=ct,quantum_third_parity=thirds,conditional_probability=w))
    return out,cost,dict(rank=rank,products=certificate,mean_upper_bound=cost)

def verify_emitted_phase(lines,expected):
    n=1+max((q for line in lines for q in B.qs(line)),default=0)
    q=[{1<<i} for i in range(n)];initial=[set(v) for v in q];bits={};phase={}
    for line in lines:
        op=line.split()[0];w=B.qs(line)
        if op=='CX':q[w[1]]^=q[w[0]];continue
        if op=='BIT_INVERT':
            bs=list(map(int,re.findall(r'\bb(\d+)\b',line)))
            bits.setdefault(bs[0],{bs[0]})
            bits[bs[0]]^=bits.setdefault(bs[1],{bs[1]}) if len(bs)>1 else {None}
            continue
        poly={0}
        if op!='NEG':
            for wire in w:
                result=set()
                for a in poly:
                    for b in q[wire]:result^={a|b}
                poly=result
        assert op in ['Z','CZ','CCZ','NEG']
        cond=condition(line)
        if cond:
            b=int(re.findall(r'\bb(\d+)\b',cond)[0]);controls=bits.setdefault(b,{b})
        else:controls={None}
        for b in controls:phase.setdefault(b,set()).symmetric_difference_update(poly)
    wanted={None if not c else int(re.findall(r'\bb(\d+)\b',c)[0]):v for c,v in expected.items() if v}
    assert q==initial and all(v=={b} for b,v in bits.items())
    assert {c:v for c,v in phase.items() if v}==wanted


def transform(lines):
    contexts=classical_contexts(lines)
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
        replacement,cost,joint=joint_emit(groups,a,b,contexts[first])
        if cost>1:out.append(lines[i]);i+=1;continue
        verify_emitted_phase(replacement,groups)
        records.append(dict(start=first,stop=stop,target=t,controls=[a,b],affine=sorted(affine),old_toffolis=1,new_toffolis=sum(l.startswith('CCZ ') for l in replacement),expected_conditional_mean=cost,joint=joint,
                            old_ops=stop-first,new_ops=len(replacement),measurement=bit,conditional_scope='preserved'))
        out+=replacement;i=stop
    return out,records

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
    out,records=transform(Path(args.input).read_text().splitlines());p=Path(args.output);p.write_text('\n'.join(out)+'\n')
    p.with_suffix('.phase_scratch.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(dict(rewrites=len(records),saved_static_toffolis=sum(1-r['new_toffolis'] for r in records),records=records),indent=2))
