"""Close the remaining Q67 lifetimes in the frozen cap66 raw circuit.

Compose three in-place curvature decoders in the original coordinate frame,
then borrow affine-redundant QROM outputs, trade two clean parent helpers for
dirty multi-target updates, and inline simple clean AND fanouts.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ('radical_norm','radical_phase','round5_arithmetic','round5_memory','official/kickmix')]
import kickmix as km
import borrow_allocator as B
import inplace_alias_decoder as D
import short_alias_decoder as S
import qrom_affine_borrow as Q
import qrom_parent_trade as T
import inline_and_fanout as I

def aliases(lines):
    long=json.loads((ROOT/'round5_arithmetic/inplace31_restored.json').read_text())
    short=json.loads((ROOT/'round5_arithmetic/inplace19_short.json').read_text())
    # Both frozen APIs perform exact source-hash and block guards.
    D.apply_frozen_certificate(lines,long)
    S.apply_frozen_certificate(lines,short)
    assert long['proof']['status']==short['proof']['status']=='PASS'
    s,e=9649,9666
    assert lines[s]=='R q31' and lines[e-2:e]==['CX q18 q31','HMR q18 b335']
    assert [i for i,l in enumerate(lines)if 'b335'in l.split()]==[9665,20973]
    assert lines[20973]=='Z q32 if b335'
    middle=lines[s+1:e-2]
    assert all(18 not in B.qs(l)for l in middle)
    assert all(31 not in B.qs(l)[:-1]for l in middle)
    free=[B.QRE.sub(lambda m:'q18'if m[1]=='31'else m[0],l)for l in middle]
    state=Q.states_at(lines,s);old,hmr=Q.simulate(state,lines[s:e]);new,hmr2=Q.simulate(state,free)
    expected=old[:];expected[18],expected[31]=old[31],old[18]
    assert new==expected
    assert hmr2==[(b,f)for b,f in hmr if b!='b335']
    assert [f for b,f in hmr if b=='b335']==[state[18]]
    fixstate=Q.states_at(lines,20973);assert fixstate[32]==state[18]
    freeproof=dict(start=s,stop=e,old_target=31,in_place_target=18,removed_hmr='b335',
                   removed_repair=20973,old_toffolis=1,new_toffolis=1,full_domain_inputs=Q.N,
                   complete_basis_equal_under_swap=True,other_hmr_functions_unchanged=True,
                   removed_hmr_parent_equals_deferred_phase_function=True,gates=free)
    edits=[dict(start=long['start'],stop=long['stop']+1,gates=long['gates'],swap=[31,49],name='long5'),
           dict(start=s,stop=e,gates=free,swap=[18,31],name='free_short'),
           dict(start=short['start'],stop=short['stop']+1,gates=short['gates']+[short['retained_hmr']],swap=[18,19],name='short2')]
    removed={long['proof']['removed_repair']['line'],20973,short['removed_repair']['line']}
    mapping={q:q for q in range(1+max(B.qs('\n'.join(lines))))}
    def rename(l):return B.QRE.sub(lambda m:'q'+str(mapping[int(m[1])]),l)
    out=[];i=0;events={x['start']:x for x in edits}
    while i<len(lines):
        if i in events:
            ev=events[i];out +=[rename(l)for l in ev['gates']]
            a,b=ev['swap'];mapping[a],mapping[b]=mapping[b],mapping[a]
            i=ev['stop'];continue
        if i not in removed:out.append(rename(lines[i]))
        i+=1
    # All original end-routing gates were renamed too. Restore the registered
    # output slots explicitly; unregistered end-state wires are all zero.
    routing=[];finalmap=dict(mapping)
    for q in range(22):
        p=finalmap[q]
        if p==q:continue
        routing.append(f'SWAP q{p} q{q}')
        for key,value in list(finalmap.items()):
            if value==p:finalmap[key]=q
            elif value==q:finalmap[key]=p
    out+=routing
    for bit in (335,336,338):assert not any(f'b{bit}'in l.split()for l in out)
    proof=dict(free_alias=freeproof,long_certificate='round5_arithmetic/inplace31_restored.json',
               short_certificate='round5_arithmetic/inplace19_short.json',
               accumulated_coordinate_permutation=mapping,final_input_routing=routing,
               extra_unconditional_toffolis=1,
               phase_reason='Each omitted independent random HMR phase has exactly one equal deferred Z phase; both cancel on every legal input. The reversible replacement retains the computed target in the old wire. All subsequent gates and remaining measurements follow the accumulated coordinate permutation.')
    return out,proof

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',default='round5_memory/both_late66.raw.kmx.gz');ap.add_argument('--output',default='round5_memory/closed66.raw.kmx.gz');a=ap.parse_args()
    p=Path(a.input);raw=gzip.decompress(p.read_bytes()).decode()if p.suffix=='.gz'else p.read_text();lines=raw.splitlines()
    out,alias=aliases(lines);print('ALIASES',max(B.live_count(out)),flush=True)
    out,qrom=Q.transform(out);print('AFFINE_QROM',qrom['rewrites'],max(B.live_count(out)),flush=True)
    out,parents=T.transform(out);print('PARENT_TRADES',parents['rewrites'],max(B.live_count(out)),flush=True)
    out,leaf=I.transform(out);print('INLINE_LEAVES',leaf['rewrites'],max(B.live_count(out)),flush=True)
    before_recolor_peak=max(B.live_count(out));out,allocation=B.recolor(out)
    text='\n'.join(out)+'\n';p=Path(a.output);p.write_bytes(gzip.compress(text.encode(),mtime=0))
    statistics=km.Circuit(text).operation_statistics()
    proof=dict(source_sha256=hashlib.sha256(raw.encode()).hexdigest(),output_text_sha256=hashlib.sha256(text.encode()).hexdigest(),
               Q=allocation['Q'],peak_live=allocation['peak_live'],before_recolor_peak=before_recolor_peak,
               static_toffolis=statistics.num_toffoli_like,
               T=statistics.num_t_like,fine=statistics.num_z_pow(min_clifford_hierarchy_level=4),
               extra_unconditional_toffolis=alias['extra_unconditional_toffolis']+parents['extra_unconditional_toffolis']-leaf['saved_static_toffolis'],
               aliases=alias,qrom_affine=qrom,parent_trades=parents,inline_leaves=leaf,
               allocator_routing=allocation['routing'])
    p.with_suffix('.proof.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('RESULT',json.dumps({k:v for k,v in proof.items()if k not in('aliases','qrom_affine','parent_trades','inline_leaves','allocator_routing')}),flush=True)

if __name__=='__main__':main()
