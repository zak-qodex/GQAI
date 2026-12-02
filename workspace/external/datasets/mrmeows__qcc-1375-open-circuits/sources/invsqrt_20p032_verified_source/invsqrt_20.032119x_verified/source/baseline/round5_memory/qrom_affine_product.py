"""Choose a dirty output frame whose first control product is affine.

For an original parent update F*U + F*c*V, choose the p coordinate L
with L.U=1, L.V=0, and a legal-domain affine identity L*c=A with A.V=0.
Then the first CCX(p,c,q) of the dirty three-Toffoli construction becomes
free CNOTs into q. The two update Toffolis match the original clean cost.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ('round5_memory','radical_norm')]
import qrom_affine_borrow as Q
import qrom_parent_trade as T
import borrow_allocator as B

def add(basis,value,mask):
    while value:
        pivot=value.bit_length()-1
        if pivot not in basis:basis[pivot]=(value,mask);return value,mask
        v,m=basis[pivot];value^=v;mask^=m
    return value,mask

def express(basis,value):
    mask=0
    while value:
        pivot=value.bit_length()-1
        if pivot not in basis:return None
        v,m=basis[pivot];value^=v;mask^=m
    return mask

def fit(state,block,active):
    variables=sorted((active|set(block['U'])|set(block['V']))-{block['temporary']})
    n=len(variables);U=set(block['U']);V=set(block['V']);c=block['controls'][2]
    basis={}
    # Constant affine term, L*c columns, then affine representation columns.
    add(basis,Q.FULL,1<<(2*n))
    for i,q in enumerate(variables):
        value=(state[q]&state[c])|(int(q in U)<<Q.N)|(int(q in V)<<(Q.N+1))
        add(basis,value,1<<i)
    for i,q in enumerate(variables):
        value=state[q]|(int(q in V)<<(Q.N+2))
        add(basis,value,1<<(n+i))
    solution=express(basis,1<<Q.N)
    if solution is None:return None,dict(variables=variables,rank=len(basis),status='NO_AFFINE_CONTROL_PRODUCT')
    L={q for i,q in enumerate(variables)if solution>>i&1}
    A={q for i,q in enumerate(variables)if solution>>(n+i)&1}
    constant=bool(solution>>(2*n)&1)
    lv=0;av=Q.FULL if constant else 0
    for q in L:lv^=state[q]
    for q in A:av^=state[q]
    assert lv&state[c]==av
    assert len(L&U)%2==1 and len(L&V)%2==0 and len(A&V)%2==0
    return dict(L=sorted(L),A=sorted(A),constant=constant),dict(variables=variables,rank=len(basis),status='PASS')

def row_transform(row,frame):
    row=set(row)
    for a,b in frame:
        if b in row:row.symmetric_difference_update({a})
    return row

def frame_for(block,relation):
    U,V=set(block['U']),set(block['V']);p=min(U);frame=[]
    for r in sorted(U-{p}):
        frame.append((p,r))
        if p in V:V.symmetric_difference_update({r})
    q=min(V-{p})
    for r in sorted(V-{q}):frame.append((q,r))
    L=row_transform(relation['L'],frame)
    assert p in L and q not in L
    frame +=[(r,p)for r in sorted(L-{p})]
    A=row_transform(relation['A'],frame)
    assert q not in A
    return p,q,frame,A

def transform(lines,cap=66):
    counts=B.live_count(lines);active=set(range(22));starts={}
    candidates=Q.blocks(lines);indices={b['start']for b in candidates}
    for i,l in enumerate(lines):
        if i in indices:starts[i]=set(active)
        if not l.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):active.update(B.qs(l))
        if l.startswith('HMR '):active.remove(B.qs(l)[0])
    out=[];prev=0;records=[]
    for b in candidates:
        s,e=b['start'],b['stop']
        if max(counts[s:e])<=cap:continue
        if not T.outcome_has_no_later_reader(lines,e,b['bit']):continue
        state=Q.states_at(lines,s);relation,meta=fit(state,b,starts[s])
        if relation is None:
            print('AFFINE_PRODUCT_MISS',s,flush=True);records.append(dict(**b,**meta));continue
        p,q,frame,A=frame_for(b,relation);a,bcontrol,c=b['controls']
        gates=[f'CX q{x} q{y}'for x,y in frame]
        affine=([f'X q{q}']if relation['constant']else[])+[f'CX q{x} q{q}'for x in sorted(A)]
        new=gates+affine+[f'CCX q{a} q{bcontrol} q{p}',f'CCX q{p} q{c} q{q}']+gates[::-1]
        oldstate,hmr=Q.simulate(state,lines[s:e]);newstate,newhmr=Q.simulate(state,new)
        assert oldstate==newstate and not newhmr
        assert hmr==[(b['bit'],state[a]&state[bcontrol])]
        out+=lines[prev:s]+new;prev=e
        records.append(dict(**b,**meta,relation=relation,frame=frame,coordinates=[p,q],
                            all_domain_inputs=Q.N,complete_basis_equal=True,
                            removed_hmr_canceled_by_old_CZ=True,extra_unconditional_toffolis=0,new=new))
        print('AFFINE_PRODUCT_SAVE',s,'coordinates',p,q,'relation',relation,flush=True)
    out+=lines[prev:]
    out,fallback=T.transform(out,cap)
    return out,dict(rewrites=sum(r['status']=='PASS'for r in records)+fallback['rewrites'],
                    extra_unconditional_toffolis=fallback['extra_unconditional_toffolis'],
                    affine_product_records=records,fallback=fallback)

if __name__=='__main__':
    import close66
    close66.T=type('ProductModule',(),{'transform':staticmethod(transform)})
    if '--output'not in sys.argv:sys.argv+=['--output','round5_memory/closed66_product.raw.kmx.gz']
    close66.main()
