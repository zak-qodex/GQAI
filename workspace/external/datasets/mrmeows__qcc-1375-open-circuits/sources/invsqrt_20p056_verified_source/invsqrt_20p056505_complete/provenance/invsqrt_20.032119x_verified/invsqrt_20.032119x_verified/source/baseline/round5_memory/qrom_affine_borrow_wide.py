"""Allow stable control and dirty-child signals inside an invariant frame.

Only the borrowed pivot must avoid controls and the child pivot. Other
frame inputs may include them; the U,V invariants account for child updates.
This leaves the original four-borrow module and frozen outputs unchanged.
"""
import sys
import qrom_affine_borrow as Q

def relation(state,block,active):
    forbidden_pivots={block['temporary'],block['child_pivot'],*block['controls']}
    variables=sorted((active|set(block['U'])|set(block['V']))-{block['temporary']})
    columns=[Q.FULL]+[state[q]|(int(q in block['U'])<<Q.N)|(int(q in block['V'])<<(Q.N+1))for q in variables]
    basis={};kernels=[]
    for i,value in enumerate(columns):
        mask=1<<i
        while value:
            p=value.bit_length()-1
            if p not in basis:basis[p]=(value,mask);break
            v,m=basis[p];value^=v;mask^=m
        if not value and mask>>1:kernels.append(mask)
    candidates=[]
    for mask in kernels:
        terms=[q for i,q in enumerate(variables,1)if mask>>i&1]
        for pivot in set(terms)-forbidden_pivots:
            candidates.append((len(terms),int(pivot not in active),pivot,bool(mask&1),[q for q in terms if q!=pivot]))
    meta=dict(affine_invariant_nullity=len(kernels),variables=variables,allowed_stable_controls_in_frame=True)
    if not candidates:return None,meta
    _,_,pivot,const,rest=min(candidates)
    value=Q.FULL if const else 0
    for q in [pivot]+rest:value^=state[q]
    assert not value
    assert sum(q in block['U']for q in [pivot]+rest)%2==0
    assert sum(q in block['V']for q in [pivot]+rest)%2==0
    return dict(pivot=pivot,constant=const,other_wires=rest),meta

if __name__=='__main__':
    import close66
    Q.relation=relation
    # Caller supplies a fresh --output; never overwrite the frozen four-frame
    # candidate when this wrapper is invoked without arguments.
    if '--output'not in sys.argv:sys.argv+=['--output','round5_memory/closed66_wide.raw.kmx.gz']
    close66.main()
