"""Compute seven coarse curvature outputs early; leave output67 until last.

The six-bit57 function uses a shared Shannon factor, with one temporary
product and two output products: three Toffolis instead of five.
"""
from pathlib import Path
import json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round3_memory'))
import coarse_four as F
from implicit_curvature import parity_product_gates,phase_parity_product

def program(mapping,extra,cert,bit):
    def phys(q):return mapping.get(q,q)
    out=[]
    for record in cert['early_coarse']:out+=F.relation_gates(record,mapping)
    shared=cert['shared57'];helper=phys(44);target=phys(57)
    partner=[phys(q) for q in shared['partner']]
    out+=parity_product_gates(helper,[16],partner,[])
    out+=parity_product_gates(target,[phys(q) for q in shared['factor']],
            [phys(q) for q in shared['linear_partner']]+[helper],[])
    out+=parity_product_gates(target,[phys(q) for q in shared['second_product'][0]],
            [phys(q) for q in shared['second_product'][1]],[phys(q) for q in shared['linear']])
    out += [f'HMR q{helper} b{bit}',f'PUSH_CONDITION if b{bit}']
    out += phase_parity_product([16],partner,[])+['POP_CONDITION']
    for target in [58,59]:out+=F.relation_gates(next(r for r in extra['relations'] if r['target']==target),mapping)
    out+=F.relation_gates(cert['late44'],mapping)
    out+=F.relation_gates(cert['late67'],mapping)
    return out

def transform(lines,extra=None,direct=None):
    old,report=F.transform(lines,extra,direct)
    mapping={int(k):v for k,v in report['wire_map'].items()}
    start=report['start']+report['coarse_shared_four']['new_direct_ops']
    stop=report['coarse_shared_four']['new_checkpoint']
    before=F.C.states_at(old,start);expected=F.C.states_at(old,stop)
    for q in [42,44,57,58,59,67,75,76]:assert before[mapping[q]]==0,('nonzero post-seed target',q)
    cert=json.loads((ROOT/'round3_memory/coarse_scheduled_late67.json').read_text())
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(old))))
    replacement=program(mapping,extra,cert,bit)
    result=old[:start]+replacement+old[stop:];new_stop=start+len(replacement)
    actual=F.C.states_at(result,new_stop)
    assert actual==expected,[(q,a==b) for q,(a,b) in enumerate(zip(actual,expected)) if a!=b]
    report['scheduled_coarse']=dict(start=start,old_checkpoint=stop,new_checkpoint=new_stop,
        old_ops=stop-start,new_ops=len(replacement),old_toffolis=sum(l.startswith('CCX ') for l in old[start:stop]),
        new_toffolis=sum(l.startswith('CCX ') for l in replacement),helper_wire=mapping[44],random_measurement=bit,
        verified_inputs=F.C.N,certificate=cert)
    return result,report
