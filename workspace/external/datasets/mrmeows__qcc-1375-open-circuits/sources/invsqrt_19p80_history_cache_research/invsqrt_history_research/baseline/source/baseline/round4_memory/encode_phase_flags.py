"""Store both low-shift flags inside the shifted phase word.

The physical shift2 leaves its lowest two word slots zero when f2=1 and
its overflow slots zero when f2=0. Multiplex each low/overflow pair into
one slot and put f2/f1 into the two low slots. This clears two flag wires.
Only affected raw reads acquire a cubic term; a stationary dirty input
implements each such term exactly. Deferred HMR repair is synthesized from
the complete raw Boolean polynomials, with small flag products shared.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'gate'),str(ROOT/'qubit'),str(ROOT/'radical_phase'),str(ROOT/'radical_norm')]
from phase_mux_stream import raw_polynomial,poly_mul
from implicit_curvature import parity_product_gates
from address_probe import states_at,N
import borrow_allocator as B

F1,F2,F4,F8=62,46,60,65
BUFFERS=[74,75]
FLAGSET={F1,F2,F4,F8}
OLDWORD=[46,62,57,22,23,47,48,24,25,66,49,63,50,26,27,51,52,28,58]

def swap(a,b):return [f'CX q{a} q{b}',f'CX q{b} q{a}',f'CX q{a} q{b}']

def encoder(bit):
    out=['CX q46 q69']+swap(64,46)+['X q46','CCX q46 q69 q64','X q46',f'HMR q64 b{bit}']
    out+=['CX q62 q73']+swap(41,62)+['X q46','CCX q46 q73 q41','X q46',f'HMR q41 b{bit+1}']
    return out

def decoder():
    out=['X q46','CCX q46 q73 q41','X q46']+swap(41,62)+['CX q62 q73']
    out+=['X q46','CCX q46 q69 q64','X q46']+swap(64,46)+['CX q46 q69']
    return out

def parity_prep(terms):
    terms=set(terms);pivot=min(terms-{-1})
    gates=([f'X q{pivot}'] if -1 in terms else [])+[f'CX q{q} q{pivot}' for q in sorted(terms-{-1,pivot})]
    return pivot,gates

def triple(target,left,middle,data,dirty=0):
    if not middle:return []
    if middle==[-1]:return parity_product_gates(target,left,[data],[])
    a,ga=parity_prep(left);b,gb=parity_prep(middle)
    assert len({a,b,data,dirty,target})==5
    return ga+gb+[f'CCX q{a} q{b} q{dirty}',f'CCX q{data} q{dirty} q{target}',
                  f'CCX q{a} q{b} q{dirty}',f'CCX q{data} q{dirty} q{target}']+list(reversed(gb))+list(reversed(ga))

def quadratic(target,poly):
    out=[];rows={F4:set(),F8:set()}
    for term in sorted(poly):
        wires=[q for q in range(78) if term>>q&1]
        if len(wires)==0:out.append(f'X q{target}')
        elif len(wires)==1:out.append(f'CX q{wires[0]} q{target}')
        else:
            assert len(wires)==2
            flags=set(wires)&{F4,F8};assert len(flags)==1,wires
            f=next(iter(flags));data=next(q for q in wires if q!=f);rows[f].add(data)
    if rows[F4] and rows[F4]==rows[F8]:
        out+=parity_product_gates(target,[F4,F8],sorted(rows[F4]),[])
    else:
        for flag in [F4,F8]:
            if rows[flag]:out+=parity_product_gates(target,[flag],sorted(rows[flag]),[])
    return out

def raw_read(target,poly):
    affected=[q for q in [46,62,69,73] if any(term>>q&1 for term in poly)]
    assert len(affected)<=1,affected
    if not affected:return quadratic(target,poly),set(poly)
    data=affected[0];rest={term for term in poly if not(term>>data&1)}
    coefficient={term^(1<<data) for term in poly if term>>data&1}
    assert all(term==0 or term in {1<<F4,1<<F8} for term in coefficient)
    left=[F2]+([-1] if data in [46,62] else [])
    middle=[-1 if term==0 else term.bit_length()-1 for term in sorted(coefficient)]
    stored=69 if data in [46,69] else 73
    sub={1<<stored|(1<<F2)}
    if data in [46,62]:sub.add(1<<stored)
    rewritten=set(rest)^poly_mul(coefficient,sub)
    return quadratic(target,rest)+triple(target,left,middle,stored),rewritten

def bilinear(target,poly,flagset):
    out=[];rows={f:set() for f in sorted(flagset)}
    for term in sorted(poly):
        wires=[q for q in range(78) if term>>q&1]
        if not wires:out.append(f'X q{target}')
        elif len(wires)==1:out.append(f'CX q{wires[0]} q{target}')
        else:
            assert len(wires)==2;flags=set(wires)&set(flagset);assert len(flags)==1,wires
            f=next(iter(flags));rows[f].add(next(q for q in wires if q!=f))
    flags=sorted(flagset);vectors=[sum(1<<q for q in rows[f]) for f in flags]
    base={};basis=[];coordinates=[]
    for value in vectors:
        v=value;comb=0
        while v:
            pivot=v.bit_length()-1
            if pivot in base:v^=base[pivot][0];comb^=base[pivot][1]
            else:
                j=len(basis);basis.append(value);base[pivot]=(v,comb^(1<<j));comb=1<<j;break
        coordinates.append(comb)
    for j,value in enumerate(basis):
        left=[f for i,f in enumerate(flags) if coordinates[i]>>j&1]
        right=[q for q in range(78) if value>>q&1]
        out+=parity_product_gates(target,left,right,[])
    return out

def cached_raw_read(target,poly,cache=64):
    affected=[q for q in [46,62,69,73] if any(term>>q&1 for term in poly)]
    if not affected:return quadratic(target,poly),None
    assert len(affected)==1
    data=affected[0];rest={term for term in poly if not(term>>data&1)}
    coefficient={term^(1<<data) for term in poly if term>>data&1}
    controls=tuple(sorted(term.bit_length()-1 for term in coefficient if term))
    assert controls
    coded=set(coefficient) if data in [46,62] else set()
    if 0 in coefficient:coded^={1<<F2}
    coded^={1<<cache}
    stored=69 if data in [46,69] else 73
    rewritten=rest^{term|(1<<stored) for term in coded}
    return bilinear(target,rewritten,{F2,F4,F8,cache}),controls

def grouped_terms(specs,controlled):
    groups={}
    for i,spec in enumerate(specs):
        poly=poly_mul(spec['newpoly'],{1<<F1}) if controlled else spec['newpoly']
        for term in poly:
            flags=tuple(sorted(q for q in FLAGSET if term>>q&1))
            others=[q for q in range(78) if term>>q&1 and q not in FLAGSET]
            assert len(others)==1,(term,flags,others)
            groups.setdefault(flags,[]).append((i,others[0]))
    return groups

def repair_group(records,flagwire,bit):
    return [('Z' if flagwire is None else 'CZ')+' '+('' if flagwire is None else f'q{flagwire} ')+f'q{data} if b{bit+i}' for i,data in records]

def repairs(specs,bit,cachebit,controlled):
    groups=grouped_terms(specs,controlled);out=[]
    for flags in sorted(groups):
        if len(flags)<=1:out+=repair_group(groups[flags],None if not flags else flags[0],bit)
    shared=tuple(sorted((F1,F2)))
    for flags in sorted(groups):
        if len(flags)!=2 or (controlled and flags==shared):continue
        a,b=flags;out += [f'CCX q{a} q{b} q74']+repair_group(groups[flags],74,bit)
        out += [f'HMR q74 b{cachebit}',f'CZ q{a} q{b} if b{cachebit}']
    if controlled and (shared in groups or any(len(f)==3 for f in groups)):
        a,b=shared;out += [f'CCX q{a} q{b} q74']
        out+=repair_group(groups.get(shared,[]),74,bit)
        for flags in sorted(groups):
            if len(flags)!=3:continue
            assert set(shared)<=set(flags);c=next(q for q in flags if q not in shared)
            out += [f'CCX q74 q{c} q75']+repair_group(groups[flags],75,bit)
            out += [f'HMR q75 b{cachebit}',f'CZ q74 q{c} if b{cachebit}']
        out += [f'HMR q74 b{cachebit}',f'CZ q{a} q{b} if b{cachebit}']
    assert all(len(flags)<=3 for flags in groups)
    return out

def symbolic(initial,lines):
    q=[set(v) for v in initial];bits={};phase={};nextm=0;rot=[];stack=[]
    for line in lines:
        op=line.split()[0];v=B.qs(line)
        if op=='PUSH_CONDITION':
            cond=int(re.findall(r'\bb(\d+)\b',line)[0]);stack.append((cond,[set(v) for v in q]));continue
        if op=='POP_CONDITION':_,saved=stack.pop();assert saved==q;continue
        if op=='X':q[v[0]]^={0}
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=poly_mul(q[v[0]],q[v[1]])
        elif op=='CSWAP':
            c,a,b=v;d=poly_mul(q[c],q[a]^q[b]);q[a]^=d;q[b]^=d
        elif op=='R':assert not q[v[0]]
        elif op=='HMR':
            b=int(re.findall(r'\bb(\d+)\b',line)[0]);bits[b]={nextm};phase[nextm]=set(q[v[0]]);nextm+=1;q[v[0]]=set()
        elif op=='BIT_INVERT':
            a,b=map(int,re.findall(r'\bb(\d+)\b',line));bits[a]^=bits[b]
        elif op=='Z_POW':rot.append((line.split()[2],set(q[v[0]])))
        elif op in ['Z','CZ','NEG']:
            p={0} if op=='NEG' else q[v[0]] if op=='Z' else poly_mul(q[v[0]],q[v[1]])
            conds=re.findall(r'\bb(\d+)\b',line)
            cond=int(conds[0]) if conds else stack[-1][0] if stack else None
            assert cond is not None
            for measurement in bits[cond]:phase[measurement]^=p
        else:raise ValueError(line)
    assert not stack
    return q,phase,rot

def numeric(initial,lines):
    q=list(initial);full=(1<<N)-1;rot=[];stack=[]
    for line in lines:
        op=line.split()[0];v=B.qs(line)
        if op=='PUSH_CONDITION':stack.append(q.copy())
        elif op=='POP_CONDITION':assert stack.pop()==q
        elif op=='X':q[v[0]]^=full
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='CSWAP':
            c,a,b=v;d=q[c]&(q[a]^q[b]);q[a]^=d;q[b]^=d
        elif op in ['R','HMR']:q[v[0]]=0
        elif op=='Z_POW':rot.append((line.split()[2],q[v[0]]))
    assert not stack
    return q,rot

def transform(lines,cached=False):
    a=next(i for i,l in enumerate(lines) if l=='CCX q64 q58 q69')
    start=next(i for i in range(a,len(lines)) if lines[i]=='CX q46 q74')
    stop=next(i for i in range(start,len(lines)) if lines[i]=='CSWAP q64 q46 q57')
    rotations=[i for i in range(start,stop) if lines[i].startswith('Z_POW ')]
    assert len(rotations)==29
    specs=[];canonical=[];word=OLDWORD+[73,69]
    for j,r in enumerate(rotations):
        current=74 if j%2==0 else 75;old=75 if current==74 else 74
        assert B.qs(lines[r])==[old]
        poly=set()
        if j<len(word):poly.add(1<<word[j])
        for flag,shift in [(60,4),(65,8)]:
            for k in [j,j-shift]:
                if 0<=k<len(word):poly^={1<<flag|1<<word[k]}
        block,newpoly=raw_read(current,poly)
        controls=None
        if cached:block,controls=cached_raw_read(current,poly)
        specs.append(dict(current=current,old=old,poly=poly,newpoly=newpoly,block=block,cache_controls=controls,angle=lines[r].split()[2]))
        canonical+=quadratic(current,poly)+['X q41',f'CSWAP q41 q{old} q{current}','X q41',
                    f'Z_POW q{old} {lines[r].split()[2]}',f'HMR q{old} b{j}']
    canonical.append(f'HMR q{specs[-1]["current"]} b29')
    fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))));readbit=fresh+2;cachebit=readbit+len(specs)+1
    body=encoder(fresh)
    for i,spec in enumerate(specs):
        if spec['cache_controls'] and (i==0 or specs[i-1]['cache_controls']!=spec['cache_controls']):
            body+=parity_product_gates(64,[F2],list(spec['cache_controls']),[])
        body+=spec['block']+[f'X q{F1}',f'CSWAP q{F1} q{spec["old"]} q{spec["current"]}',f'X q{F1}',
             f'Z_POW q{spec["old"]} {spec["angle"]}',f'HMR q{spec["old"]} b{readbit+i}']
        if spec['cache_controls'] and (i+1==len(specs) or specs[i+1]['cache_controls']!=spec['cache_controls']):
            body += [f'HMR q64 b{cachebit}']+[f'CZ q{F2} q{f} if b{cachebit}' for f in spec['cache_controls']]
    body.append(f'HMR q{specs[-1]["current"]} b{readbit+len(specs)}')
    body+=repairs(specs,readbit,cachebit,False)
    body += [f'BIT_INVERT b{readbit+i} if b{readbit+i+1}' for i in range(len(specs))]
    body+=repairs(specs,readbit,cachebit,True)+decoder()
    # Formal identity over arbitrary19-bit words, all16 flag patterns and a
    # dirty helper. HMR phase is tracked separately for each independent bit.
    initial=[set() for _ in range(100)]
    for j,wire in enumerate([41,64,60,65]+OLDWORD+[0]):initial[wire]={1<<j}
    shifted,_,_=symbolic(initial,lines[a:start])
    old_end,_,oldrot=symbolic(shifted,canonical)
    new_end,phases,newrot=symbolic(shifted,body)
    assert new_end==shifted==old_end
    assert oldrot==newrot
    assert all(not p for p in phases.values()),{m:len(p) for m,p in phases.items() if p}
    result=lines[:start]+body+lines[stop:]
    actual_entry=states_at(lines,start)
    expected,actual_old_rot=numeric(actual_entry,lines[start:stop])
    actual,actual_new_rot=numeric(actual_entry,body)
    assert expected==actual
    assert actual_old_rot==actual_new_rot
    oldlive=B.live_count(lines);newlive=B.live_count(result)
    report=dict(start=start,stop=stop,new_stop=start+len(body),cached_flag_product=cached,old_phase_peak=max(oldlive[a:stop]),
                new_phase_peak=max(newlive[a:start+len(body)]),old_body_toffolis=sum(l.startswith(('CCX ','CSWAP ')) for l in lines[start:stop]),
                new_body_toffolis=sum(l.startswith(('CCX ','CSWAP ')) for l in body),
                symbolic_quantum_variables=24,symbolic_independent_measurements=len(phases),
                symbolic_phase_exact=True,symbolic_rotation_features_identical=True,
                complete_legal_domain_basis_check=N,angles=[s['angle'] for s in specs],
                affected_reads=[i for i,s in enumerate(specs) if s['newpoly']!=s['poly']])
    return result,report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cached',action='store_true');args=ap.parse_args()
    out,report=transform(Path(args.input).read_text().splitlines(),args.cached);p=Path(args.output);p.write_text('\n'.join(out)+'\n')
    p.with_suffix('.encode.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
