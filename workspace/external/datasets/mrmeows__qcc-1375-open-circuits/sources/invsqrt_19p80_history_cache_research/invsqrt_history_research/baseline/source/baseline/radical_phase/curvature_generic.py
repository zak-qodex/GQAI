"""Rebuild, factor, and schedule curvature outputs in recolored circuits.

Lookup outputs are matched to their current physical wires by exhaustive
Boolean truth functions.  Internal tree lifetimes are versioned separately.
An omitted58 is reconstructed before the existing implicit76 that reads it;
the remaining extra outputs follow76.  The actual emitted replacement is
checked against every original Boolean wire over the complete legal domain.
"""
from pathlib import Path
import argparse,json,re,sys
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'qubit'),str(ROOT/'gate'),str(ROOT/'qrom')]
from implicit_curvature import parity_product_gates
from dirty_leaf import transform as leaf_transform
from dirty_complement import transform as complement_transform
from address_probe import states_at,unpack,N,LW
from address_park import outer_runs
QRE=re.compile(r'\bq(\d+)\b')
def qs(line):return list(map(int,QRE.findall(line)))

def transform(L,extra=None,direct=None):
    outer=outer_runs(L)[0][0];firstphase=next(i for i,l in enumerate(L) if l.startswith('Z_POW '))
    starts=[]
    for i in range(firstphase,outer-2):
        if L[i]=='X q21' and L[i+1].startswith('CCX q18 q21 ') and L[i+2]=='X q21':starts.append(i)
    assert len(starts)==2,starts
    start=starts[0]
    runs=[];i=start
    while i<outer:
        if not L[i].startswith('CX q14 '):i+=1;continue
        a=i;word=[]
        while i<outer and L[i].startswith('CX q14 '):word.append(qs(L[i])[1]);i+=1
        if len(word)==8:runs.append((a,word))
    assert len(runs)==2,runs
    checkpoint=runs[0][0];rword=runs[0][1]
    q=states_at(L,checkpoint)
    addr=sum(unpack(q[14+i]).astype(np.uint16)<<i for i in range(8))
    base_table=json.loads((ROOT/'qubit/tables.json').read_text())
    for logical,physical in zip(LW,outer_runs(L)[0][2]):
        values=np.array(base_table[str(logical)]['values'],dtype=np.uint8)[addr]
        expected=int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')
        assert q[physical]==expected,('constant_word',logical,physical)
    C=json.loads((ROOT/'gate/curvature_table.json').read_text());table=np.array(C['table'],dtype=np.uint16)
    mapping={}
    for j,a in enumerate(C['outputs']):
        values=((table[addr]>>j)&1).astype(np.uint8)
        packed=int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')
        matches=[w for w,v in enumerate(q) if v==packed]
        assert len(matches)==1,(a,matches)
        mapping[a]=matches[0]
    assert [mapping[a] for a in [59,58,44,72,71,63,42,75]]==rword
    extra_relations=[] if extra is None else extra['relations']
    direct_relations=[] if direct is None else direct['relations']
    if direct_relations:
        omitted={42,44,67,75,76}|{r['target'] for r in extra_relations}
        direct_relations=[r for r in direct_relations if r['target'] not in omitted]
    if extra_relations or direct_relations:
        mapping.update(dict(zip(LW,outer_runs(L)[0][2])))
        initial_needed=set()
        for r in extra_relations+direct_relations:
            initial_needed.update(r['linear'])
            for a,b in r['products']:initial_needed.update(a);initial_needed.update(b)
        for logical in sorted(initial_needed-{-1}-set(range(14,22))-set(mapping)):
            values=np.array(base_table[str(logical)]['values'],dtype=np.uint8)[addr]
            packed=int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')
            matches=[w for w,v in enumerate(q) if v==packed]
            assert matches,(logical,matches)
            mapping[logical]=matches[0]
    tail=[f'X q{mapping[a]}' for a in [63,71,58]]
    end=next(i+3 for i in range(start,checkpoint) if L[i:i+3]==tail)
    # Verify the two new products against complete legal-domain states.
    full=(1<<N)-1
    relations=[(44,[57,68,20],[57,63,68,75,17,19],[42,57,68,72,17,18,20]),
               (67,[72],[68,76,19,20],[-1,42,68,72,75,19,20])]
    def phys(a):return mapping.get(a,a)
    def value(v):
        out=0
        for a in v:out^=full if a==-1 else q[phys(a)]
        return out
    for t,a,b,c in relations:assert q[phys(t)]==((value(a)&value(b))^value(c))
    for r in extra_relations+direct_relations:
        got=value(r['linear'])
        for a,b in r['products']:got^=value(a)&value(b)
        assert got==q[phys(r['target'])],r['target']
    base=(ROOT/'baseline.kmx').read_text().splitlines()[C['start']:C['end']]
    selected={42,44,67,75,76}|{r['target'] for r in extra_relations}
    last={a:1+max((i for i,l in enumerate(base) if l.startswith(f'HMR q{a} ')),default=-1) for a in C['outputs']}
    retained=[]
    for i,l in enumerate(base):
        v=qs(l);op=l.split()[0]
        if any(a in v and i>=last[a] for a in selected):
            assert op in ('X','CX') and v[-1] in selected,(i,l)
            continue
        retained.append((i,l))
    # Allocate every internal HMR-delimited lifetime separately. Final output
    # lifetimes use the established physical coefficients, all others are
    # disjoint logical temporaries until the final allocator runs.
    newq=1+max(map(int,QRE.findall('\n'.join(L))));active={};block=[]
    for i,l in retained:
        for a in qs(l):
            if a in active:continue
            if 14<=a<22:active[a]=a
            elif a in mapping and i>=last[a]:active[a]=mapping[a]
            else:active[a]=newq;newq+=1
        block.append(QRE.sub(lambda m:'q'+str(active[int(m[1])]),l))
        if l.startswith('HMR '):active.pop(qs(l)[0])
    block,leaf=leaf_transform(block,stop=len(block));block,comp=complement_transform(block)
    old_block=block
    if direct is not None:
        assert {r['target'] for r in direct_relations}==set(C['outputs'])-selected
        before=states_at(L,start);block=[]
        # The supplied lookup completes a pending complement of address18.
        # Restore that affine address convention before evaluating formulas
        # whose certificates use the normalized address at the checkpoint.
        for a in range(14,22):
            if before[a]!=q[a]:
                assert before[a]^q[a]==full,(a,'non-affine address change')
                block.append(f'X q{a}');before[a]^=full
        for r in direct_relations:
            assert before[phys(r['target'])]==0,r['target']
            needed=set(r['linear'])
            for a,b in r['products']:needed.update(a);needed.update(b)
            for a in needed-{-1}:assert before[phys(a)]==q[phys(a)],('changed direct control',a)
            for a,b in r['products']:
                block+=parity_product_gates(phys(r['target']),[phys(v) if v!=-1 else -1 for v in a],
                                           [phys(v) if v!=-1 else -1 for v in b],[])
            for a in r['linear']:
                block.append(f'X q{phys(r["target"])}' if a==-1 else f'CX q{phys(a)} q{phys(r["target"])}')
            before[phys(r['target'])]=q[phys(r['target'])]
    def relation_controls(r):
        needed=set(r['linear'])
        for a,b in r['products']:needed.update(a);needed.update(b)
        return needed
    def relation_gates(r):
        gates=[]
        for a,b in r['products']:
            gates+=parity_product_gates(phys(r['target']),[phys(v) if v!=-1 else -1 for v in a],[phys(v) if v!=-1 else -1 for v in b],[])
        for a in r['linear']:
            gates.append(f'X q{phys(r["target"])}' if a==-1 else f'CX q{phys(a)} q{phys(r["target"])}')
        return gates
    # Existing implicit76 depends on58.  When58 itself is omitted from the
    # tree, its independent decoder must run after42/75 but before76.  The
    # other extra outputs may depend on76 and are therefore decoded later.
    middle=L[end:checkpoint];early58=None;remaining_extras=extra_relations
    if 58 in selected:
        early58=next(r for r in extra_relations if r['target']==58)
        ready=(set(C['outputs'])-selected)|{42,75}
        missing=relation_controls(early58)&set(C['outputs'])-ready
        assert not missing,('58 must be reconstructed before implicit76',sorted(missing))
        pattern=parity_product_gates(phys(76),[phys(42),21],[phys(58),18],[])
        hits=[i for i in range(len(middle)-len(pattern)+1) if middle[i:i+len(pattern)]==pattern]
        assert len(hits)==1,('implicit76 block',hits,pattern)
        at=hits[0];middle=middle[:at]+relation_gates(early58)+middle[at:]
        remaining_extras=[r for r in extra_relations if r['target']!=58]
    reconstruct=[]
    available_curvature=(set(C['outputs'])-selected)|{42,75,76}|({58} if early58 else set())
    for r in remaining_extras:
        needed=relation_controls(r)
        assert needed&set(C['outputs'])<=available_curvature,('unready curvature control',r['target'])
        reconstruct+=relation_gates(r)
        available_curvature.add(r['target'])
    for t,a,b,c in relations:
        reconstruct+=parity_product_gates(phys(t),[phys(v) for v in a],[phys(v) for v in b],[phys(v) if v!=-1 else -1 for v in c])
    out=L[:start]+block+middle+reconstruct+L[checkpoint:]
    # Validate the actual emitted replacement, not merely its individual
    # table identities.  This catches scheduling cycles whose forward and
    # inverse arithmetic could otherwise cancel at the final register.
    replacement_checkpoint=start+len(block)+len(middle)+len(reconstruct)
    emitted=states_at(out,replacement_checkpoint)
    for wire,expected in enumerate(q):
        assert emitted[wire]==expected,('replacement checkpoint mismatch',wire)
    for wire in range(len(q),len(emitted)):
        assert emitted[wire]==0,('replacement scratch not clean',wire)
    return out,{'start':start,'end':end,'checkpoint':checkpoint,'wire_map':mapping,'extra_toffolis':2+sum(len(r['products']) for r in extra_relations),
                'verified_inputs':N,'removed_outputs':sorted(selected),'leaf_rewrites':len(leaf),'complement_rewrites':len(comp),
                'old_lookup_ops':end-start,'new_lookup_ops':len(block),'relations':relations,'extra_relations':extra_relations,
                'direct_relations':direct_relations,
                'early58_before76':early58 is not None,
                'replacement_checkpoint':replacement_checkpoint,
                'checkpoint_verified_inputs':N,'checkpoint_verified_original_wires':len(q),
                'checkpoint_clean_new_scratch':len(emitted)-len(q),
                'lookup_next_logical_wire':1+max(map(int,QRE.findall('\n'.join(L+old_block)))),
                'direct_toffoli_saving':sum(l.startswith(('CCX ','CSWAP ','CCZ ')) for l in old_block)-sum(l.startswith(('CCX ','CSWAP ','CCZ ')) for l in block)}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--extra',type=Path);ap.add_argument('--direct',type=Path);a=ap.parse_args()
    L,r=transform(a.input.read_text().splitlines(),json.loads(a.extra.read_text()) if a.extra else None,json.loads(a.direct.read_text()) if a.direct else None);a.output.write_text('\n'.join(L)+'\n');a.output.with_suffix('.curvature.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k not in ('extra_relations','direct_relations','relations','wire_map')},flush=True)
