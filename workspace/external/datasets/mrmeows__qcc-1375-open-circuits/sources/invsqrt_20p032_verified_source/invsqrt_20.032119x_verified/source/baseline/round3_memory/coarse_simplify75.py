"""Remove the temporary R-top reconstruction used only to obtain curvature75.

An exact 256-address identity gives75 directly from curvature42 and address
bits19,20. This replaces two Toffolis and an HMR repair with one Toffoli.
"""
from pathlib import Path
import re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round3_memory'))
import coarse_four as F
from implicit_curvature import parity_product_gates,phase_parity_product

def transform(lines,extra=None,direct=None):
    old,report=F.transform(lines,extra,direct);mapping={int(k):v for k,v in report['wire_map'].items()}
    start=report['start'];checkpoint=report['coarse_shared_four']['new_checkpoint'];expected=F.C.states_at(old,checkpoint)
    left=[19,20];right=[mapping[73],19];linear=[-1,19];hits=[]
    for temporary in range(1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(old))))):
        if temporary in {19,20,mapping[42],mapping[73],mapping[75]}:continue
        prefix=parity_product_gates(temporary,left,right,linear)
        prefix+=parity_product_gates(mapping[75],[temporary,mapping[42]],[mapping[73],mapping[42]],[])
        for i in range(start,checkpoint-len(prefix)):
            if old[i:i+len(prefix)]!=prefix:continue
            hmr=old[i+len(prefix)];assert hmr.startswith(f'HMR q{temporary} ')
            bit=hmr.split()[-1];repair=[hmr,f'PUSH_CONDITION if {bit}']+phase_parity_product(left,right,linear)+['POP_CONDITION']
            assert old[i+len(prefix):i+len(prefix)+len(repair)]==repair
            hits.append((i,i+len(prefix)+len(repair),temporary,bit))
    assert len(hits)==1,hits
    first,last,temporary,bit=hits[0]
    assert sum(bool(re.search(r'\b'+bit+r'\b',line)) for line in old)==2,(bit,'outcome used outside local repair')
    new=parity_product_gates(mapping[75],[19,20],[19,mapping[42]],[-1,20,mapping[42]])
    result=old[:first]+new+old[last:];new_checkpoint=checkpoint+len(new)-(last-first)
    actual=F.C.states_at(result,new_checkpoint)
    assert actual==expected,[(q,a==b) for q,(a,b) in enumerate(zip(actual,expected)) if a!=b]
    report['direct75']=dict(start=first,removed_ops=last-first,new_ops=len(new),removed_toffolis=2,new_toffolis=1,
                            removed_random_measurement=bit,released_temporary=temporary,new_checkpoint=new_checkpoint,
                            verified_inputs=F.C.N,relation=dict(target=75,products=[[[19,20],[19,42]]],linear=[-1,20,42]))
    return result,report
