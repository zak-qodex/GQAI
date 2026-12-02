"""Certify a complete curvature build with every omitted output initially zero.

This checks data availability, not just identities on an already completed
lookup.  In particular, curvature58 is reconstructed before its consumer76.
"""
from pathlib import Path
import json
import sys

import curvature_extra_l3 as C
sys.path.insert(0,'radical_phase')
from address_probe import states_at,N

def relation(target,left,right,linear):
    return {'target':target,'products':[[left,right]],'linear':linear,'toffolis':1}

FIXED={
    42:relation(42,[47,71],[47,63],[-1,73]),
    48:relation(48,[19,20],[73,19],[-1,19]),
    75:relation(75,[48,42],[73,42],[]),
    76:relation(76,[42,21],[58,18],[]),
    44:relation(44,[57,68,20],[57,63,68,75,17,19],[42,57,68,72,17,18,20]),
    67:relation(67,[72],[68,76,19,20],[-1,42,68,72,75,19,20]),
}

def run(label,ref,mask,verified_inputs=None):
    omitted_l=[61,28]+([55] if label=='l3' else [])
    early=json.loads(Path(f'radical_newton/curvature_{label}_58_before76.json').read_text())
    if label=='l2':
        direct=json.loads(Path('radical_newton/curvature_direct3_l2_staged15.json').read_text())
        extra=json.loads(Path('radical_newton/curvature_l2_extra4_staged.json').read_text())
    else:
        direct=json.loads(Path('radical_newton/curvature_direct5_l3.json').read_text())
        direct['relations']=[r for r in direct['relations'] if r['target'] in [63,71,72]]
        extra=json.loads(Path('radical_newton/curvature_l3_57_68_58_59.json').read_text())
    restfile=Path(f'radical_newton/curvature_{label}_rest_after76.json')
    if restfile.exists():
        rest=json.loads(restfile.read_text())
    else:
        rest={**extra,'targets':[r['target'] for r in extra['relations'] if r['target']!=58],
              'relations':[r for r in extra['relations'] if r['target']!=58],
              'omit':[44,67,48]+omitted_l,'staged':True,
              'stage':'after42/75/58/76, before44/67'}
        restfile.write_text(json.dumps(rest,indent=2))
    state=dict(ref)
    unavailable=set(omitted_l+[48]+C.C['outputs'])
    for q in unavailable:state[q]=0
    available=set(state)-unavailable
    order=[]
    def apply(r):
        target=r['target'];assert target not in available,('already live',target)
        needed=set(r['linear'])
        for a,b in r['products']:needed.update(a);needed.update(b)
        assert needed-{-1}<=available,('unready inputs',target,sorted(needed-{-1}-available))
        def parity(vs):
            v=0
            for q in vs:v^=mask if q==-1 else state[q]
            return v
        value=parity(r['linear'])
        for a,b in r['products']:value^=parity(a)&parity(b)
        assert value==ref[target],('wrong output',target)
        state[target]=value;available.add(target);order.append(target)
    for r in direct['relations']:apply(r)
    apply(FIXED[42]);apply(FIXED[48]);apply(FIXED[75])
    state[48]=0;available.remove(48)
    apply(early['relations'][0]);apply(FIXED[76])
    for r in rest['relations']:apply(r)
    apply(FIXED[44]);apply(FIXED[67])
    assert all(state[q]==ref[q] for q in C.C['outputs'])
    result={'label':label,'construction_order':order,'omitted_l':omitted_l,
            'early_toffolis':5,'remaining_extra_toffolis':sum(r['toffolis'] for r in rest['relations']),
            'direct_toffolis':sum(r['toffolis'] for r in direct['relations']),
            'verified_addresses':256,'dependency_check':'PASS','all_curvature_outputs_match':True}
    if verified_inputs:result['verified_inputs']=verified_inputs
    Path(f'radical_newton/curvature_{label}_pipeline_certificate.json').write_text(json.dumps(result,indent=2))
    print('PASS',label,result,flush=True)

if __name__=='__main__':
    for label in ['l2','l3']:run(label,C.H.ALL,(1<<256)-1)
    qs=states_at(Path('baseline.kmx').read_text().splitlines(),7631)
    ref={q:qs[q] for q in C.H.ALL}
    for label in ['l2','l3']:run(label,ref,(1<<N)-1,N)
