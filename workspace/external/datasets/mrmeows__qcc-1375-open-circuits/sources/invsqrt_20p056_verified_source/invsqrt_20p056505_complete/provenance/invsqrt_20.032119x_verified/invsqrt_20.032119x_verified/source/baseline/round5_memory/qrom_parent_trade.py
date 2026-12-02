"""Remove a clean unary-QROM parent with a three-Toffoli dirty update.

The old block adds F*U + F*c*V to its arbitrary dirty outputs, F=a*b.
An invertible CNOT frame maps U,V to independent coordinates p,q.
CCX(p,c,q); CCX(a,b,p); CCX(p,c,q) implements the two updates using
three Toffolis rather than two, with no clean temporary or measurement.
"""
from pathlib import Path
import itertools,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_norm'),str(ROOT/'round5_memory')]
import borrow_allocator as B
import qrom_affine_borrow as A

def outcome_has_no_later_reader(lines,start,bit):
    """A deleted random outcome must be unused until an unconditional overwrite."""
    depth=0
    for i,line in enumerate(lines):
        p=line.split()
        if i>=start and bit in p:
            writer=(p[0]=='HMR'and p[2]==bit)or(p[0]in['BIT_STORE0','BIT_STORE1']and p[1]==bit)
            return writer and depth==0 and ' if ' not in line
        if p[0]=='PUSH_CONDITION':depth+=1
        elif p[0]=='POP_CONDITION':depth-=1;assert depth>=0
    return True

def transform(lines,cap=66):
    counts=B.live_count(lines);out=[];records=[];prev=0
    for block in A.blocks(lines):
        s,e=block['start'],block['stop']
        if max(counts[s:e])<=cap:continue
        bit=block['bit']
        if not outcome_has_no_later_reader(lines,e,bit):continue
        U,V=set(block['U']),set(block['V']);p=min(U);frame=[]
        for r in sorted(U-{p}):
            frame.append((p,r))
            if p in V:V.symmetric_difference_update({r})
        assert V-{p},'Dependent update vectors need a separate simpler rule'
        q=min(V-{p})
        for r in sorted(V-{q}):frame.append((q,r))
        gates=[f'CX q{a} q{b}'for a,b in frame]
        a,b,c=block['controls']
        new=gates+[f'CCX q{p} q{c} q{q}',f'CCX q{a} q{b} q{p}',f'CCX q{p} q{c} q{q}']+gates[::-1]
        for av,bv,cv,pv,qv,m in itertools.product((0,1),repeat=6):
            f=av&bv;pp=pv;qq=qv^(pp&cv);pp^=f;qq^=pp&cv
            assert pp==pv^f and qq==qv^(f&cv)
            assert ((m&f)^(m&av&bv))==0
        state=A.states_at(lines,s)
        oldstate,hmr=A.simulate(state,lines[s:e]);newstate,newhmr=A.simulate(state,new)
        assert oldstate==newstate and not newhmr
        assert hmr==[(bit,state[a]&state[b])]
        out+=lines[prev:s]+new;prev=e
        records.append(dict(**block,coordinates=[p,q],frame=frame,all_domain_inputs=A.N,
                            complete_basis_equal=True,arbitrary_dirty_identity_cases=64,
                            removed_random_hmr_exactly_canceled_by_old_CZ=True,
                            extra_unconditional_toffolis=1,new=new))
    out+=lines[prev:]
    return out,dict(rewrites=len(records),extra_unconditional_toffolis=len(records),records=records)
