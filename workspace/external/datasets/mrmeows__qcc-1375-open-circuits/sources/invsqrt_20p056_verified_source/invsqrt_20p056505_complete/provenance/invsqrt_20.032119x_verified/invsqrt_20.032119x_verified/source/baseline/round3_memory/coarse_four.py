"""Joint coarse curvature with one helper converted in place to output68.

The five ANF features and the first three outputs occupy eight clean wires.
The final output is made in the ab feature's wire, so four outputs and four
remaining helpers still occupy only eight. Four X measurements erase the
remaining helpers, with immediate CZ corrections and no input branching.
"""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round3_memory'))
import coarse_curvature as S
from implicit_curvature import parity_product_gates
C=S.C;ORIGINAL=S.ORIGINAL
TARGETS=[72,63,71,68]
HELPER_IDS=[42,44,57,58]

def inverse_rows(rows):
    n=len(rows);a=list(rows);b=[1<<j for j in range(n)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k]>>j&1)
        a[j],a[k]=a[k],a[j];b[j],b[k]=b[k],b[j]
        for k in range(n):
            if k!=j and a[k]>>j&1:a[k]^=a[j];b[k]^=b[j]
    assert a==[1<<j for j in range(n)]
    return b

def program(cert,mapping,bit):
    assert cert['demoted_A_monomial']==3
    columns=cert['columns'];matrix=[sum(((c>>j)&1)<<k for k,c in enumerate(columns)) for j in range(5)]
    coordinate=S.linear_map_gates(list(range(17,22)),inverse_rows(matrix))
    av=[17,18,19];bv=[20,21];af={1:17,2:18,4:19};bf={1:20,2:21}
    pool=iter(mapping[q] for q in HELPER_IDS);out=coordinate.copy();helpers=[]
    for mask in [3,5,6,7]:
        q=mapping[68] if mask==3 else next(pool)
        if mask==7:left,right=af[5],av[1]
        else:left,right=[av[j] for j in range(3) if mask>>j&1]
        out += [f'R q{q}',f'CCX q{left} q{right} q{q}']
        if mask!=3:helpers.append((q,left,right))
        af[mask]=q
    q=next(pool);out += [f'R q{q}',f'CCX q{bv[0]} q{bv[1]} q{q}'];helpers.append((q,bv[0],bv[1]));bf[3]=q
    for j,(target,subset) in enumerate(zip(TARGETS,cert['output_basis'])):
        co=[(v&subset).bit_count()&1 for v in cert['anf']]
        cols=[sum(co[a+(b<<3)]<<(a-1) for a in range(1,8)) for b in range(1,4)]
        terms=S.factor_columns(cols)
        if j<3:out.append(f'R q{mapping[target]}')
        else:
            assert target==68 and co[3]==1 and all(co[3+(b<<3)]==0 for b in range(1,4))
        if co[0]:out.append(f'X q{mapping[target]}')
        for a in range(1,8):
            if co[a] and not(j==3 and a==3):out.append(f'CX q{af[a]} q{mapping[target]}')
        for b in range(1,4):
            if co[b<<3]:out.append(f'CX q{bf[b]} q{mapping[target]}')
        for leftmask,rightmask in terms:
            left=[af[a] for a in range(1,8) if leftmask>>(a-1)&1]
            right=[bf[b] for b in range(1,4) if rightmask>>(b-1)&1]
            assert mapping[target] not in left+right
            out+=parity_product_gates(mapping[target],left,right,[])
    out+=S.linear_map_gates([mapping[q] for q in TARGETS],inverse_rows(cert['output_basis']))
    for q,a,b in reversed(helpers):out += [f'HMR q{q} b{bit}',f'CZ q{a} q{b} if b{bit}']
    out+=list(reversed(coordinate))
    assert sum(line.startswith('CCX ') for line in out)==cert['toffolis']==12
    return out,helpers

def relation_gates(relation,mapping):
    def phys(q):return mapping.get(q,q)
    target=phys(relation['target']);gates=[]
    for a,b in relation['products']:
        gates+=parity_product_gates(target,[phys(q) for q in a],[phys(q) for q in b],[])
    for q in relation['linear']:
        gates.append(f'X q{target}' if q==-1 else f'CX q{phys(q)} q{target}')
    return gates

def transform(lines,extra=None,direct=None):
    old,report=ORIGINAL(lines,extra,direct)
    cert=json.loads((ROOT/'round3_memory/coarse_four_12.json').read_text())
    start=report['start'];stop=start+report['new_lookup_ops'];checkpoint=report['replacement_checkpoint']
    mapping={int(k):v for k,v in report['wire_map'].items()}
    before=C.states_at(old,start);old_lookup=C.states_at(old,stop);expected=C.states_at(old,checkpoint)
    prefix=[];full=(1<<C.N)-1
    for q in range(14,22):
        if before[q]!=old_lookup[q]:assert before[q]^old_lookup[q]==full;prefix.append(f'X q{q}')
    for q in [mapping[t] for t in TARGETS+HELPER_IDS]:assert before[q]==0,('nonzero shared target',q)
    extra68=next(r for r in extra['relations'] if r['target']==68)
    removed=relation_gates(extra68,mapping)
    hits=[i for i in range(stop,checkpoint-len(removed)+1) if old[i:i+len(removed)]==removed]
    assert len(hits)==1,('extra68 decoder match',hits)
    erase=hits[0]
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(old))))
    block,helpers=program(cert,mapping,bit);block=prefix+block
    result=old[:start]+block+old[stop:erase]+old[erase+len(removed):]
    new_checkpoint=checkpoint+len(block)-(stop-start)-len(removed)
    actual=C.states_at(result,new_checkpoint)
    assert actual==expected,[(q,a==b) for q,(a,b) in enumerate(zip(actual,expected)) if a!=b]
    report['coarse_shared_four']=dict(certificate=cert,helper_wires=helpers,
        helper_converted_to_output=mapping[68],old_combined_toffolis=23,new_combined_toffolis=12,
        old_direct_ops=stop-start,new_direct_ops=len(block),removed_extra68_ops=len(removed),
        verified_inputs=C.N,verified_original_wires=len(expected),new_checkpoint=new_checkpoint)
    return result,report
