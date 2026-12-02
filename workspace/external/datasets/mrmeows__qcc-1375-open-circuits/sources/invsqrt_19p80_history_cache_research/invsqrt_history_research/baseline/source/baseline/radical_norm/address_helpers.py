"""Park normalized address wires during outer Horner arithmetic.

Each input is HMR erased with a fresh uniformly random outcome.  The saved
constant coefficient word is restored by inverse outer Horner before decoding
the input as an exact quadratic function.  A Z controlled by the saved random
outcome then repairs the deferred measurement phase.  No input value is read
into a classical condition.
"""
from pathlib import Path
import argparse,json,re,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'qubit'))
sys.path.insert(0,str(HERE.parent/'radical_phase'))
from implicit_curvature import parity_product_gates,phase_parity_product
from address_probe import LW

QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))

def outer_runs(lines):
    result=[];i=0
    while i<len(lines):
        if not lines[i].startswith('CX q13 '):i+=1;continue
        start=i;word=[]
        while i<len(lines) and lines[i].startswith('CX q13 '):
            q=qs(lines[i])[1];word.append(q);i+=1
            if i<len(lines) and lines[i].startswith(f'HMR q{q} '):i+=1
        if len(word)==len(LW):result.append((start,i,word))
    assert len(result)==4,result
    assert all(x[2]==result[0][2] for x in result)
    return result

def validate_certificate(certificate):
    data=json.loads((HERE.parent/'qubit/tables.json').read_text());full=(1<<256)-1
    values={q:sum(int(v)<<i for i,v in enumerate(data[str(q)]['values'])) for q in LW}
    for j in range(8):values[14+j]=sum(((a>>j)&1)<<a for a in range(256))
    def parity(terms):
        v=0
        for q in terms:v^=values[q]
        return v
    for helper in certificate.get('helpers',[]):
        values[helper['target']]=parity(helper['left'])&parity(helper['right'])
    if 'decode_steps' in certificate:
        original=values.copy();known=set(values)-set(certificate['park'])
        for q in certificate['park']:values[q]=0
        for step in certificate['decode_steps']:
            if 'cx' in step:
                a,b=step['cx'];assert a in known and b in known;values[b]^=values[a]
                continue
            r=step['relation'];target=r['target'];assert target not in known
            used=set(r['linear'])
            for a,b in r['products']:used.update(a);used.update(b)
            assert used<=known,(target,used-known)
            value=(full if r['constant'] else 0)^parity(r['linear'])
            for left,right in r['products']:value^=parity(left)&parity(right)
            expected=0
            for q in r['function']:expected^=original[q]
            assert value==expected,target
            values[target]=value;known.add(target)
        for q in certificate['park']:assert values[q]==original[q],q
        return
    for r in certificate['relations']:
        value=(full if r['constant'] else 0)^parity(r['linear'])
        for left,right in r['products']:value^=parity(left)&parity(right)
        assert value==values[r['target']],r['target']

def transform(lines,certificate,targets=None,early=True):
    validate_certificate(certificate)
    sequential='decode_steps' in certificate
    records=[s['relation'] for s in certificate['decode_steps'] if 'relation' in s] if sequential else certificate['relations']
    relations={r['target']:r for r in records}
    targets=sorted(relations if targets is None else targets)
    assert set(targets)<=set(relations)
    lines=list(lines);hoisted=False;renamed_top=None;hoisted_top_wire=None
    # The delayed derivative high bit uses q19/q20.  Materialize it before
    # parking those inputs.  Its q73/address controls are unchanged across
    # this interval, and q48 was clean throughout the interval.
    if early and set(targets)&{19,20}:
        outer=outer_runs(lines)[0][0];matches=[]
        for i in range(outer-9):
            if lines[i:i+2]!=['CX q20 q19','CX q19 q20']:continue
            if not lines[i+2].startswith('CX ') or qs(lines[i+2])[1]!=20:continue
            high=qs(lines[i+2])[0]
            if not lines[i+3].startswith('CCX q19 q20 '):continue
            target=qs(lines[i+3])[-1]
            pattern=parity_product_gates(target,[19,20],[high,19],[-1,19])
            if lines[i:i+len(pattern)]==pattern:matches.append((i,high,target,pattern))
        if matches:
            old,high,target,pattern=matches[-1]
            # Sequential decoders may also park q16, whose last inner-row
            # control occurs later than the derivative-top controls.  That
            # independent use need not delay materializing the top bit.
            required={19,20} if sequential or certificate.get('helpers') else set(targets)
            touch=max(i for i in range(old) if required&set(map(int,re.findall(r'\bq(\d+)\b',lines[i]))))
            new=touch+1
            assert not any(high in qs(l) for l in lines[new:old])
            if any(target in qs(l) for l in lines[new:old]):
                fresh=1+max(map(int,QRE.findall('\n'.join(lines))))
                release=next(i for i in range(old+len(pattern),len(lines)) if lines[i].startswith(f'HMR q{target} '))
                def rename(l):return QRE.sub(lambda m:'q'+str(fresh if int(m[1])==target else int(m[1])),l)
                lines[old:release+1]=[rename(l) for l in lines[old:release+1]]
                pattern=[rename(l) for l in pattern];renamed_top=[target,fresh,release]
                hoisted_top_wire=fresh
            else:hoisted_top_wire=target
            lines=lines[:new]+pattern+lines[new:old]+lines[old+len(pattern):];hoisted=True
    runs=outer_runs(lines);word=runs[0][2];wiremap=dict(zip(LW,word))
    start=runs[0][0];end=runs[-1][0];delayed={};erase_at={q:start for q in targets}
    if early:
        erase_at={q:1+max(i for i in range(start) if q in qs(lines[i])) for q in targets}
        start=min(erase_at.values())
        for at in erase_at.values():
            assert sum(l.startswith('PUSH_CONDITION')-l.startswith('POP_CONDITION') for l in lines[:at])==0
    for q in word:
        assert lines[end]==f'CX q13 q{q}',(end,lines[end],q)
        end+=1
        if lines[end].startswith(f'HMR q{q} '):
            delayed[end]=lines[end];end+=1
    for target,at in erase_at.items():
        for i,l in enumerate(lines[at:end],at):assert target not in qs(l),(target,i,l)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    erasures={}
    for i,q in enumerate(targets):erasures.setdefault(erase_at[q],[]).append(f'HMR q{q} b{bit+i}')
    restore=[];toff=0
    fresh=1+max(map(int,QRE.findall('\n'.join(lines))))
    for j,helper in enumerate(certificate.get('helpers',[])):
        wiremap[helper['target']]=fresh+j
        restore+=parity_product_gates(fresh+j,[wiremap.get(p,p) for p in helper['left']],
                                     [wiremap.get(p,p) for p in helper['right']],[])
        toff+=1
    steps=certificate['decode_steps'] if sequential else [{'relation':relations[q]} for q in targets]
    for step in steps:
        if 'cx' in step:
            a,b=step['cx'];restore.append(f'CX q{a} q{b}');continue
        r=step['relation'];q=r['target'];i=targets.index(q)
        if not sequential:assert not(set(targets)&set(r['linear']))
        for left,right in r['products']:
            if not sequential:assert not(set(targets)&(set(left)|set(right)))
            restore+=parity_product_gates(q,[wiremap.get(p,p) for p in left],[wiremap.get(p,p) for p in right],[]);toff+=1
        if r['constant']:restore.append(f'X q{q}')
        restore += [f'CX q{wiremap.get(p,p)} q{q}' for p in r['linear']]
        if not sequential:restore.append(f'Z q{q} if b{bit+i}')
    if sequential:restore += [f'Z q{q} if b{bit+i}' for i,q in enumerate(targets)]
    helper_bit=bit+len(targets)
    for helper in reversed(certificate.get('helpers',[])):
        restore += [f'HMR q{wiremap[helper["target"]]} b{helper_bit}',f'PUSH_CONDITION if b{helper_bit}']
        restore += phase_parity_product([wiremap.get(p,p) for p in helper['left']],
                                        [wiremap.get(p,p) for p in helper['right']],[])
        restore += ['POP_CONDITION']
    out=[]
    for i,l in enumerate(lines):
        out+=erasures.get(i,[])
        if i==end:out+=restore+list(delayed.values())
        if i not in delayed:out.append(l)
    # Exhaustive basis check also verifies that the retained coefficient word
    # really has its original table values at the decoder checkpoint.
    import cache_products_general as C
    C.analyze(out,3133452)
    return out,{'targets':targets,'extra_toffolis':toff,'start':start,'end':end,
                'verified_inputs':3133452,'certificate':certificate,
                'delayed_coefficient_measurements':len(delayed),'early':early,'hoisted_q48':hoisted,
                'coefficient_wire_map':wiremap,'renamed_top_lifetime':renamed_top,'erase_at':erase_at,
                'hoisted_top_wire':hoisted_top_wire,
                'measurement_phase_repair':'Z on reconstructed input controlled by its independent HMR outcome'}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--certificate',type=Path,default=HERE/'address_quadratic3.json')
    ap.add_argument('--targets',type=int,nargs='+');ap.add_argument('--allocate',action='store_true')
    ap.add_argument('--late',action='store_true')
    args=ap.parse_args();L,report=transform(args.input.read_text().splitlines(),json.loads(args.certificate.read_text()),args.targets,not args.late)
    if args.allocate:
        sys.path.insert(0,str(HERE.parent/'radical_linear'));import parked_input_allocator as PA
        L,report['allocation']=PA.recolor(L)
    args.output.write_text('\n'.join(L)+'\n');args.output.with_suffix('.parking.json').write_text(json.dumps(report,indent=2))
    import kickmix as km
    c=km.Circuit('\n'.join(L)+'\n');c.to_file(args.output.with_suffix('.kmb'),format='kmb')
    print('Q',c.num_qubits,'T',c.operation_statistics().num_toffoli_like,'parked',report['targets'],'extraT',report['extra_toffolis'])
