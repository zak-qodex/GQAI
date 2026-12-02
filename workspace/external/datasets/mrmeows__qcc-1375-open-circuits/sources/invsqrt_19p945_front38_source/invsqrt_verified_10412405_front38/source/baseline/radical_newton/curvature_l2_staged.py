"""Curvature reconstruction with only L61 and L28 absent.

Certificate relation order matters: later relations may read an earlier target.
"""
from pathlib import Path
import json
import sys
import itertools

import curvature_extra_l3 as C
H=C.H

OMIT=[44,67,48,61,28]
TARGETS=[57,68,58,59]

def get_extras():
    # Solve the first two together while all four outputs remain omitted.
    first=H.search(TARGETS[:2],omit=OMIT+TARGETS[2:],products=5,tries=50,seed=9910)
    assert first.get('found') is not False
    results=list(first['relations'])
    # Either order for the last two is legal; find a four-product third stage.
    remaining=TARGETS[2:]
    third=None
    for target in remaining:
        r=H.search([target],omit=OMIT+[q for q in remaining if q!=target],products=4,tries=2500,seed=9911+target)
        if r.get('found') is not False:
            third=target;results+=r['relations'];break
    if third is None:
        third=remaining[0]
        r=H.search([third],omit=OMIT+[remaining[1]],products=5,tries=50,seed=9913)
        results+=r['relations']
    fourth=next(q for q in remaining if q!=third)
    r=H.search([fourth],omit=OMIT,products=4,tries=2000,seed=9914+fourth)
    if r.get('found') is False:
        r=H.search([fourth],omit=OMIT,products=5,tries=50,seed=9915+fourth)
    results+=r['relations']
    out={
        'targets':[r['target'] for r in results], 'omit':OMIT,
        'relations':results, 'staged':True, 'verified_addresses':256,
        'stage':'ordered reconstruction after42/75/76, before44/67; L61/28 omitted',
        'constant_word_wires':[q for q in C.LW if q not in OMIT],
        'derivative_table_wires':[q for q in C.RW if q not in OMIT],
        'curvature_wires':C.C['outputs'],
        'total_toffolis':sum(r['toffolis'] for r in results),
    }
    Path('radical_newton/curvature_l2_extra4_staged.json').write_text(json.dumps(out,indent=2))
    print('EXTRAS',out['targets'],[r['toffolis'] for r in results],out['total_toffolis'],flush=True)

if __name__=='__main__':
    get_extras()
